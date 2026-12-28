//! Stores behind a link. The root `zarr.json` names every array and the size of every file, so each byte range that a query
//! needs can be worked out and requested directly: no listing, no server-side code.
use hmac::{Hmac, Mac};
use sha2::{Digest, Sha256};
use std::{
    collections::HashMap,
    fs,
    io::Write,
    path::{Path, PathBuf},
    sync::{
        atomic::{AtomicU64, Ordering::Relaxed},
        Arc, Condvar, Mutex,
    },
    time::Duration,
};

/// Ranges closer than this travel in one request: cheaper than another round trip.
const GAP: u64 = 32 << 10;
/// Longer ranges are split and fetched side by side.
const PART: u64 = 8 << 20;
const PARALLEL: usize = 16;

pub fn is_link(p: &str) -> bool {
    ["http://", "https://", "s3://", "gs://"].iter().any(|x| p.starts_with(x))
}
/// A link without its query, which may hold a signature: safe to print and to store.
pub fn public(url: &str) -> &str {
    url.split('?').next().unwrap()
}

/// How to reach a private store. Everything is optional.
#[derive(Clone, Default, Debug)]
pub struct Access {
    pub headers: Vec<(String, String)>,
    pub key: Option<String>,
    pub secret: Option<String>,
    pub token: Option<String>,
    pub region: Option<String>,
    pub endpoint: Option<String>,
    /// Folder that keeps every downloaded chunk for later sessions.
    pub cache_dir: Option<PathBuf>,
    /// Memory for downloaded chunks, in bytes.
    pub cache_bytes: Option<usize>,
}

/// Key, secret and token, and the region that the user's settings name.
pub type Login = (String, String, Option<String>, Option<String>);
type Provider = Box<dyn Fn() -> Option<Login> + Send + Sync>;
/// Where current AWS credentials come from when none are given. It is asked again and again, because temporary ones expire
/// after an hour, and a download may take longer.
pub static PROVIDER: std::sync::OnceLock<Provider> = std::sync::OnceLock::new();
fn login() -> Option<Login> {
    let env = |k: &str| std::env::var(k).ok().filter(|x| !x.is_empty());
    let region = env("AWS_REGION").or(env("AWS_DEFAULT_REGION"));
    let ours = PROVIDER.get().and_then(|f| f());
    ours.or_else(|| Some((env("AWS_ACCESS_KEY_ID")?, env("AWS_SECRET_ACCESS_KEY")?, env("AWS_SESSION_TOKEN"), region)))
}

enum Site {
    /// Link without a trailing slash, and the query that belongs to every file under it.
    Link {
        base: String,
        query: String,
    },
    Bucket {
        name: String,
        key: String,
    },
}
enum Range {
    All,
    Part(u64, u64),
    Last(u64),
}
pub struct Http {
    agent: ureq::Agent,
    site: Site,
    access: Access,
    /// Region of the bucket: a guess until the server corrects it.
    region: Mutex<String>,
    login: Mutex<Option<(std::time::Instant, Option<Login>)>>,
    pub requests: AtomicU64,
    pub bytes: AtomicU64,
}
impl Http {
    pub fn new(link: &str, access: &Access) -> Self {
        let link = link.split('#').next().unwrap();
        let (path, query) = link.split_once('?').unwrap_or((link, ""));
        // a link to the root metadata means the store
        let path = path.strip_suffix("/zarr.json").unwrap_or(path);
        let env = |k: &str| std::env::var(k).ok().filter(|x| !x.is_empty());
        let mut access = access.clone();
        let mut region = access.region.clone().or(env("AWS_REGION")).or(env("AWS_DEFAULT_REGION"));
        let site = if let Some(rest) = path.strip_prefix("s3://") {
            let (bucket, key) = rest.split_once('/').unwrap_or((rest, ""));
            access.endpoint = access.endpoint.or(env("AWS_ENDPOINT_URL_S3")).or(env("AWS_ENDPOINT_URL"));
            if access.key.is_none() && region.is_none() {
                region = login().and_then(|l| l.3)
            }
            Site::Bucket { name: bucket.into(), key: key.trim_end_matches('/').into() }
        } else if let Some(rest) = path.strip_prefix("gs://") {
            let base = format!("https://storage.googleapis.com/{}", encode(rest.trim_end_matches('/')));
            Site::Link { base, query: String::new() }
        } else {
            Site::Link { base: path.trim_end_matches('/').replace(' ', "%20"), query: query.into() }
        };
        let tls = ureq::tls::TlsConfig::builder().root_certs(ureq::tls::RootCerts::PlatformVerifier).build();
        // S3 answers with a redirect without an address when the region is wrong; that is handled below
        let redirects = if matches!(site, Site::Bucket { .. }) { 0 } else { 10 };
        let agent = ureq::Agent::config_builder()
            .max_redirects(redirects)
            .tls_config(tls)
            .http_status_as_error(false)
            .timeout_connect(Some(Duration::from_secs(20)))
            .timeout_recv_response(Some(Duration::from_secs(60)))
            .timeout_recv_body(Some(Duration::from_secs(300)))
            .max_idle_connections(64)
            .max_idle_connections_per_host(PARALLEL * 2)
            .user_agent(concat!("seqzarr/", env!("CARGO_PKG_VERSION")))
            .build()
            .new_agent();
        Http {
            agent,
            site,
            access,
            region: Mutex::new(region.unwrap_or("us-east-1".into())),
            login: Default::default(),
            requests: 0.into(),
            bytes: 0.into(),
        }
    }
    fn url(&self, file: &str) -> String {
        match &self.site {
            Site::Link { base, query } => {
                let q = if query.is_empty() { String::new() } else { format!("?{query}") };
                let slash = if file.is_empty() { "" } else { "/" };
                format!("{base}{slash}{}{q}", encode(file))
            }
            Site::Bucket { name, key } => {
                let region = self.region.lock().unwrap();
                let host = match &self.access.endpoint {
                    Some(e) => format!("{}/{name}", e.trim_end_matches('/')),
                    None if name.contains('.') => format!("https://s3.{region}.amazonaws.com/{name}"),
                    None => format!("https://{name}.s3.{region}.amazonaws.com"),
                };
                let path: Vec<&str> = [key, file].into_iter().filter(|x| !x.is_empty()).collect();
                format!("{host}/{}", encode(&path.join("/")))
            }
        }
    }
    /// Credentials to sign with: the given ones, or whatever is valid now. None for public data.
    fn signer(&self) -> Option<Access> {
        if !matches!(self.site, Site::Bucket { .. }) {
            return None;
        }
        let a = &self.access;
        if a.key.is_some() {
            return (a.key.as_deref() != Some("") && a.secret.is_some()).then(|| a.clone());
        }
        if !a.headers.is_empty() {
            return None;
        }
        let mut l = self.login.lock().unwrap();
        if l.as_ref().is_none_or(|x| x.0.elapsed() > Duration::from_secs(60)) {
            *l = Some((std::time::Instant::now(), login()))
        }
        let (key, secret, token, _) = l.as_ref().unwrap().1.clone()?;
        Some(Access { key: Some(key), secret: Some(secret), token, ..Default::default() })
    }
    pub fn whole(&self, file: &str) -> Result<Vec<u8>, String> {
        self.send(file, Range::All).map(|r| r.0)
    }
    /// `n` bytes from `a`, and the size of the file.
    pub fn part(&self, file: &str, a: u64, n: u64) -> Result<(Vec<u8>, u64), String> {
        self.send(file, Range::Part(a, n))
    }
    /// The last `n` bytes of a file, and its size.
    pub fn last(&self, file: &str, n: u64) -> Result<(Vec<u8>, u64), String> {
        self.send(file, Range::Last(n))
    }
    /// One GET, repeated after passing network trouble. Returns the bytes and the full size of the file.
    fn send(&self, file: &str, range: Range) -> Result<(Vec<u8>, u64), String> {
        let mut url = self.url(file);
        let mut wait = 200;
        let mut moved = false;
        let mut last = String::new();
        let mut turn = 0;
        while turn < 6 {
            turn += 1;
            if turn > 1 && !std::mem::take(&mut moved) {
                std::thread::sleep(Duration::from_millis(wait));
                wait *= 2
            }
            let mut q = self.agent.get(&url);
            match range {
                Range::All => {}
                Range::Part(a, n) => q = q.header("Range", format!("bytes={a}-{}", a + n - 1)),
                Range::Last(n) => q = q.header("Range", format!("bytes=-{n}")),
            }
            // a compressed transfer would shift the ranges
            q = q.header("Accept-Encoding", "identity");
            for (k, v) in &self.access.headers {
                q = q.header(k, v)
            }
            if let Some(a) = self.signer() {
                let region = self.region.lock().unwrap().clone();
                for (k, v) in sign(&url, &region, &a, now()) {
                    q = q.header(k, v)
                }
            }
            self.requests.fetch_add(1, Relaxed);
            let mut r = match q.call() {
                Ok(r) => r,
                Err(e) => {
                    // the error text may repeat the link, and the link may hold a signature
                    last = e.to_string().replace(&url, public(&url));
                    continue;
                }
            };
            let status = r.status().as_u16();
            match status {
                200 | 206 => {}
                408 | 429 | 500..=599 => {
                    last = format!("the server answered {status}");
                    continue;
                }
                _ => {
                    // a bucket in another region says which one
                    let told = r.headers().get("x-amz-bucket-region").and_then(|x| x.to_str().ok());
                    let mut region = self.region.lock().unwrap();
                    if let Some(t) = told.filter(|t| matches!(self.site, Site::Bucket { .. }) && **t != *region) {
                        *region = t.into();
                        drop(region);
                        url = self.url(file);
                        moved = true;
                        last = "the bucket is in another region".into();
                        continue;
                    }
                    return Err(explain(status, &url));
                }
            }
            let total =
                r.headers().get("content-range").and_then(|x| x.to_str().ok()?.rsplit('/').next()?.parse().ok());
            if status == 200 && matches!(range, Range::Part(1.., _) | Range::Last(_)) {
                return Err(format!("{} does not support reading parts of a file (HTTP ranges)", host(&url)));
            }
            let limit = match range {
                Range::All => 1 << 32,
                Range::Part(_, n) | Range::Last(n) => n,
            };
            match r.body_mut().with_config().limit(limit + 1).read_to_vec() {
                Ok(mut b) => {
                    if let (Range::Part(a, n), Some(t)) = (&range, total) {
                        let (a, n, t): (u64, u64, u64) = (*a, *n, t);
                        if (b.len() as u64) < n.min(t.saturating_sub(a)) {
                            last = "the connection closed early".into();
                            continue;
                        }
                    }
                    if let Range::Part(_, n) = range {
                        b.truncate(n as usize)
                    }
                    self.bytes.fetch_add(b.len() as u64, Relaxed);
                    let t = total.unwrap_or(b.len() as u64);
                    return Ok((b, t));
                }
                // a server that ignores the range would send the whole file
                Err(ureq::Error::BodyExceedsLimit(_)) => {
                    return Err(format!("{} does not support reading parts of a file (HTTP ranges)", host(&url)))
                }
                Err(e) => last = e.to_string().replace(&url, public(&url)),
            }
        }
        Err(format!("{}: {last}, after 6 attempts", public(&url)))
    }
    /// Fetch (file, start, length) ranges: neighbours joined, long ones split, many at a time.
    fn ranges(&self, want: &[(String, u64, u64)]) -> Result<Vec<Vec<u8>>, String> {
        let mut order: Vec<usize> = (0..want.len()).filter(|&i| want[i].2 > 0).collect();
        order.sort_by(|&x, &y| (&want[x].0, want[x].1).cmp(&(&want[y].0, want[y].1)));
        let mut jobs: Vec<(usize, u64, u64)> = vec![]; // index of a range in the same file, start, end
        for &i in &order {
            let (f, a, n) = &want[i];
            match jobs.last_mut() {
                Some(j) if want[j.0].0 == *f && *a <= j.2 + GAP && a + n - j.1 <= PART => j.2 = j.2.max(a + n),
                _ => {
                    let mut x = *a;
                    while x < a + n {
                        let e = (x + PART).min(a + n);
                        jobs.push((i, x, e));
                        x = e
                    }
                }
            }
        }
        let next = AtomicU64::new(0);
        let done: Vec<Mutex<Option<Result<Vec<u8>, String>>>> = jobs.iter().map(|_| Mutex::new(None)).collect();
        let work = || loop {
            let k = next.fetch_add(1, Relaxed) as usize;
            let Some(&(i, a, e)) = jobs.get(k) else { break };
            *done[k].lock().unwrap() = Some(self.part(&want[i].0, a, e - a).map(|r| r.0))
        };
        if jobs.len() == 1 {
            work()
        } else {
            std::thread::scope(|s| {
                for _ in 0..jobs.len().min(PARALLEL) {
                    s.spawn(work);
                }
            })
        }
        let mut data = vec![];
        for d in done {
            data.push(d.into_inner().unwrap().unwrap()?)
        }
        let mut out = vec![vec![]; want.len()];
        for i in order {
            let (f, a, n) = &want[i];
            let mut o = Vec::with_capacity(*n as usize);
            let mut k = jobs.partition_point(|j| (&want[j.0].0, j.2) <= (f, *a));
            while o.len() < *n as usize {
                let at = a + o.len() as u64;
                let j = jobs[k];
                let from = (at - j.1) as usize;
                let to = data[k].len().min(from + *n as usize - o.len());
                if from >= to {
                    return Err(format!("{} is shorter than the store says: was it replaced?", public(&self.url(f))));
                }
                o.extend_from_slice(&data[k][from..to]);
                k += 1
            }
            out[i] = o
        }
        Ok(out)
    }
}
fn host(url: &str) -> &str {
    url.split("://").nth(1).unwrap_or(url).split('/').next().unwrap()
}
/// Percent-encode a path the way S3 signs it.
fn encode(path: &str) -> String {
    let safe = |b: u8| b.is_ascii_alphanumeric() || b"-._~/".contains(&b);
    path.bytes().map(|b| if safe(b) { (b as char).to_string() } else { format!("%{b:02X}") }).collect()
}
fn explain(status: u16, url: &str) -> String {
    let at = public(url);
    let one = url.contains("X-Amz-Signature=") || url.contains("&Signature=") || url.contains("?Signature=");
    match status {
        400 | 401 | 403 if one && at.ends_with(".zip") => {
            format!("{at}: access denied ({status}). The signed link has probably expired: make a new one")
        }
        400 | 401 | 403 if one => format!(
            "{at}: access denied ({status}). A presigned S3 link opens exactly one object, and a store is a folder. Put the store into \
             one file with seqzarr.pack(STORE, \"store.zarr.zip\") and sign that, or use a public or CloudFront link to the folder, or \
             s3://bucket/path with your AWS credentials"
        ),
        401 | 403 => format!("{at}: access denied ({status}), or the file does not exist"),
        404 => format!("{at}: not found"),
        _ => format!("{at}: the server answered {status}"),
    }
}
fn now() -> u64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs()
}
fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}
/// AWS signature version 4 for a GET without a body.
pub fn sign(url: &str, region: &str, a: &Access, time: u64) -> Vec<(&'static str, String)> {
    let mac = |k: &[u8], d: &str| {
        let mut m = Hmac::<Sha256>::new_from_slice(k).unwrap();
        m.update(d.as_bytes());
        m.finalize().into_bytes().to_vec()
    };
    // civil date from days since 1970 (Howard Hinnant's algorithm)
    let (days, sec) = ((time / 86400) as i64 + 719468, time % 86400);
    let (era, doe) = (days / 146097, days % 146097);
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let (d, m) = (doy - (153 * mp + 2) / 5 + 1, if mp < 10 { mp + 3 } else { mp - 9 });
    let y = yoe + era * 400 + (m <= 2) as i64;
    let date = format!("{y:04}{m:02}{d:02}");
    let stamp = format!("{date}T{:02}{:02}{:02}Z", sec / 3600, sec / 60 % 60, sec % 60);
    let path = public(url).split("://").nth(1).unwrap().split_once('/').map_or("", |x| x.1);
    let empty = hex(&Sha256::digest(b""));
    let mut h =
        vec![("host", host(url).to_string()), ("x-amz-content-sha256", empty.clone()), ("x-amz-date", stamp.clone())];
    if let Some(t) = a.token.as_ref().filter(|t| !t.is_empty()) {
        h.push(("x-amz-security-token", t.clone()))
    }
    let names = h.iter().map(|x| x.0).collect::<Vec<_>>().join(";");
    let lines: String = h.iter().map(|(k, v)| format!("{k}:{v}\n")).collect();
    let request = format!("GET\n/{path}\n\n{lines}\n{names}\n{empty}");
    let scope = format!("{date}/{region}/s3/aws4_request");
    let text = format!("AWS4-HMAC-SHA256\n{stamp}\n{scope}\n{}", hex(&Sha256::digest(request.as_bytes())));
    let k = mac(format!("AWS4{}", a.secret.as_deref().unwrap_or("")).as_bytes(), &date);
    let k = ["s3", "aws4_request"].iter().fold(mac(&k, region), |k, d| mac(&k, d));
    let sig = hex(&mac(&k, &text));
    let auth = format!(
        "AWS4-HMAC-SHA256 Credential={}/{scope}, SignedHeaders={names}, Signature={sig}",
        a.key.as_deref().unwrap_or("")
    );
    h.remove(0); // the client sends the host itself
    h.push(("authorization", auth));
    h
}

/// Where the files of a store are.
pub enum Files {
    Dir(PathBuf),
    Web(Http),
    /// One zip file without compression, here or behind a link.
    Pack(Pack),
}
impl Files {
    pub fn open(at: &str, access: &Access) -> Result<Self, String> {
        let name = public(at).trim_end_matches('/');
        if [".bam", ".cram", ".sam"].iter().any(|x| name.ends_with(x)) {
            return Err(format!("{name} is an alignment file, not a store: convert it with seqzarr.convert first"));
        }
        let zip = name.ends_with(".zip");
        let link = is_link(at).then(|| Http::new(at, access));
        Ok(match link {
            Some(h) if zip => Files::Pack(Pack::open(name, One::Web(h))?),
            Some(h) => Files::Web(h),
            None if zip && Path::new(at).is_file() => {
                Files::Pack(Pack::open(name, One::File(fs::File::open(at).map_err(|e| format!("{at}: {e}"))?))?)
            }
            None => Files::Dir(at.into()),
        })
    }
    /// The connection, when there is one.
    pub fn web(&self) -> Option<&Http> {
        match self {
            Files::Web(h) | Files::Pack(Pack { from: One::Web(h), .. }) => Some(h),
            _ => None,
        }
    }
    pub fn whole(&self, file: &str) -> Result<Vec<u8>, String> {
        match self {
            Files::Dir(d) => fs::read(d.join(file)).map_err(|e| format!("{}: {e}", d.join(file).display())),
            Files::Web(h) => h.whole(file),
            Files::Pack(p) => Ok(p.ranges(&[(file.into(), 0, p.member(file)?.1)])?.remove(0)),
        }
    }
    fn size(&self, file: &str) -> Result<u64, String> {
        match self {
            Files::Dir(d) => fs::metadata(d.join(file)).map(|m| m.len()).map_err(|e| format!("{file}: {e}")),
            Files::Web(h) => h.part(file, 0, 1).map(|r| r.1),
            Files::Pack(p) => p.member(file).map(|m| m.1),
        }
    }
    fn ranges(&self, want: &[(String, u64, u64)]) -> Result<Vec<Vec<u8>>, String> {
        match self {
            Files::Web(h) => h.ranges(want),
            Files::Pack(p) => p.ranges(want),
            Files::Dir(d) => want
                .iter()
                .map(|(f, a, n)| {
                    let mut b = vec![0; *n as usize];
                    let r = fs::File::open(d.join(f)).and_then(|f| read_at(&f, &mut b, *a));
                    r.map(|_| b).map_err(|e| format!("{f}: {e}"))
                })
                .collect(),
        }
    }
}

/// End of a packed store that is read first. `seqzarr.pack` puts the root metadata and the small arrays there.
const END: u64 = 128 << 10;
enum One {
    File(fs::File),
    Web(Http),
}
pub struct Pack {
    from: One,
    /// Start and size of every file.
    at: HashMap<String, (u64, u64)>,
    /// The end of the zip: where it starts, and its bytes.
    end: (u64, Vec<u8>),
}
fn le(b: &[u8], i: usize, n: usize) -> u64 {
    b.get(i..i + n).map_or(0, |b| b.iter().rev().fold(0, |a, &x| a << 8 | x as u64))
}
impl Pack {
    fn open(name: &str, from: One) -> Result<Self, String> {
        let (tail, size) = match &from {
            One::Web(h) => h.last("", END)?,
            One::File(f) => {
                let size = f.metadata().map_err(|e| e.to_string())?.len();
                let n = size.min(END);
                (Self::cut(&from, size - n, n)?, size)
            }
        };
        let start = size - tail.len() as u64;
        let mut p = Pack { from, at: HashMap::new(), end: (start, tail) };
        p.list(name)?;
        Ok(p)
    }
    fn cut(from: &One, a: u64, n: u64) -> Result<Vec<u8>, String> {
        match from {
            One::Web(h) => h.part("", a, n).map(|r| r.0),
            One::File(f) => {
                let mut b = vec![0; n as usize];
                read_at(f, &mut b, a).map(|_| b).map_err(|e| e.to_string())
            }
        }
    }
    /// Read the table at the end of the zip.
    fn list(&mut self, name: &str) -> Result<(), String> {
        let bad = || format!("{name}: damaged zip");
        let (from, tail) = &self.end;
        let e = (0..tail.len().saturating_sub(21)).rev().find(|&i| tail[i..].starts_with(b"PK\x05\x06"));
        let e = e.ok_or_else(|| format!("{name} is not a zip file"))?;
        let (mut n, mut len, mut off) = (le(tail, e + 10, 2), le(tail, e + 12, 4), le(tail, e + 16, 4));
        if e >= 20 && tail[e - 20..].starts_with(b"PK\x06\x07") {
            // more than 4 GB or 65,535 files
            let big = self.bytes(le(tail, e - 12, 8), 56)?;
            (n, len, off) = (le(&big, 32, 8), le(&big, 40, 8), le(&big, 48, 8))
        }
        if off + len > from + tail.len() as u64 {
            return Err(bad());
        }
        let d = self.bytes(off, len)?;
        // name, first byte of its header, size, and whether nothing follows the data
        let mut list: Vec<(String, u64, u64, bool)> = vec![];
        let mut i = 0;
        for _ in 0..n {
            if !d.get(i..).is_some_and(|x| x.starts_with(b"PK\x01\x02")) {
                return Err(bad());
            }
            let (mut packed, mut size, mut head) = (le(&d, i + 20, 4), le(&d, i + 24, 4), le(&d, i + 42, 4));
            let [a, b, c] = [28, 30, 32].map(|k| le(&d, i + k, 2) as usize);
            let key = String::from_utf8_lossy(d.get(i + 46..i + 46 + a).ok_or_else(bad)?).to_string();
            let mut x = d.get(i + 46 + a..i + 46 + a + b).ok_or_else(bad)?;
            while x.len() >= 4 {
                if le(x, 0, 2) == 1 {
                    let mut p = 4;
                    for v in [&mut size, &mut packed, &mut head] {
                        if *v == u32::MAX as u64 {
                            *v = le(x, p, 8);
                            p += 8
                        }
                    }
                }
                x = x.get(4 + le(x, 2, 2) as usize..).unwrap_or(&[])
            }
            if !key.ends_with('/') && (le(&d, i + 10, 2) != 0 || packed != size) {
                return Err(format!(
                    "{name} is a compressed zip, which cannot be read in parts: make it with seqzarr.pack, or zip -0"
                ));
            }
            list.push((key, head, size, le(&d, i + 8, 2) & 8 == 0));
            i += 46 + a + b + c
        }
        list.sort_by_key(|x| x.1);
        // people also zip the folder itself: then every name starts with it
        let root = list.iter().map(|x| &x.0).filter(|x| *x == "zarr.json" || x.ends_with("/zarr.json"));
        let root = root.min_by_key(|x| x.len()).ok_or_else(|| format!("{name} holds no Zarr store"))?;
        let root = root.trim_end_matches("zarr.json").to_string();
        let mut at = HashMap::new();
        for (k, x) in list.iter().enumerate() {
            let Some(key) = x.0.strip_prefix(&root) else { continue };
            // files lie back to back, so the next one tells where the data of this one ends
            let next = list.get(k + 1).map_or(off, |y| y.1);
            let gap = next.checked_sub(x.2).and_then(|s| s.checked_sub(x.1 + 30 + x.0.len() as u64));
            let start = if x.3 && gap.is_some_and(|g| g <= 64) {
                next - x.2
            } else {
                let h = self.bytes(x.1, 30)?;
                x.1 + 30 + le(&h, 26, 2) + le(&h, 28, 2)
            };
            at.insert(key.to_string(), (start, x.2));
        }
        self.at = at;
        Ok(())
    }
    fn member(&self, file: &str) -> Result<(u64, u64), String> {
        self.at.get(file).copied().ok_or_else(|| format!("{file} is missing in the packed store"))
    }
    /// Bytes of the zip itself.
    fn bytes(&self, a: u64, n: u64) -> Result<Vec<u8>, String> {
        let (from, tail) = &self.end;
        if a >= *from {
            let i = (a - from) as usize;
            return tail.get(i..i + n as usize).map(|x| x.to_vec()).ok_or("damaged zip".into());
        }
        Self::cut(&self.from, a, n)
    }
    fn ranges(&self, want: &[(String, u64, u64)]) -> Result<Vec<Vec<u8>>, String> {
        let mut o = vec![vec![]; want.len()];
        let (mut far, mut to) = (vec![], vec![]);
        for (i, (f, a, n)) in want.iter().enumerate().filter(|w| w.1 .2 > 0) {
            let (start, size) = self.member(f)?;
            if a + n > size {
                return Err(format!("{f} is shorter than the store says"));
            }
            match &self.from {
                One::Web(_) if start + a < self.end.0 => {
                    far.push((String::new(), start + a, *n));
                    to.push(i)
                }
                _ => o[i] = self.bytes(start + a, *n)?,
            }
        }
        if let One::Web(h) = &self.from {
            for (i, d) in to.into_iter().zip(h.ranges(&far)?) {
                o[i] = d
            }
        }
        Ok(o)
    }
}
/// Fill `b` from offset `a` of a file that other threads may be reading too.
#[cfg(unix)]
pub(crate) fn read_at(f: &fs::File, b: &mut [u8], a: u64) -> std::io::Result<()> {
    std::os::unix::fs::FileExt::read_exact_at(f, b, a)
}
#[cfg(windows)]
pub(crate) fn read_at(f: &fs::File, mut b: &mut [u8], mut a: u64) -> std::io::Result<()> {
    while !b.is_empty() {
        match std::os::windows::fs::FileExt::seek_read(f, b, a) {
            Ok(0) => return Err(std::io::ErrorKind::UnexpectedEof.into()),
            Ok(n) => {
                b = &mut b[n..];
                a += n as u64
            }
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

/// (array, chunk number). Pages of shard indexes use the array name with a leading `#`.
pub type Key = (Arc<str>, u64);
type Bytes = Arc<Vec<u8>>;
/// Files up to this size are fetched whole: the index and the data in one request.
pub const SMALL: u64 = 64 << 10;
/// Where a blob is: a range of a file, or already here.
enum Place {
    Range(String, u64, u64),
    Here(Vec<u8>),
}

/// Compressed chunks on disk, appended as they arrive. Every process writes its own file, and reads all of them on opening.
pub struct Log {
    dir: PathBuf,
    files: Vec<fs::File>,
    at: Mutex<(HashMap<Key, (usize, u64, u32)>, fs::File, u64)>,
}
impl Log {
    /// `name` separates stores that share one folder.
    pub fn open(dir: &Path, name: &str) -> std::io::Result<Self> {
        fs::create_dir_all(dir)?;
        let mut names: Vec<PathBuf> = fs::read_dir(dir)?.filter_map(|e| Some(e.ok()?.path())).collect();
        names.retain(|p| p.file_name().is_some_and(|f| f.to_string_lossy().starts_with(&format!("{name}-"))));
        names.sort();
        let mut at = HashMap::new();
        let mut files = vec![];
        for p in &names {
            let f = fs::File::open(p)?;
            let end = f.metadata()?.len();
            let mut o = 0u64;
            // record: name length (2), chunk number (8), data length (4), checksum of the data (4), name, data
            while o + 18 <= end {
                let mut h = [0u8; 18];
                read_at(&f, &mut h, o)?;
                let nl = u16::from_le_bytes([h[0], h[1]]) as u64;
                let no = u64::from_le_bytes(h[2..10].try_into().unwrap());
                let n = u32::from_le_bytes(h[10..14].try_into().unwrap());
                if o + 18 + nl + n as u64 > end {
                    break; // cut off while it was written
                }
                let mut k = vec![0; nl as usize];
                read_at(&f, &mut k, o + 18)?;
                at.insert((Arc::from(String::from_utf8_lossy(&k).as_ref()), no), (files.len(), o + 14, n));
                o += 18 + nl + n as u64
            }
            files.push(f)
        }
        let own = dir.join(format!("{name}-{}-{}.chunks", std::process::id(), now()));
        let w = fs::OpenOptions::new().create(true).append(true).open(&own)?;
        let len = w.metadata()?.len();
        files.push(fs::File::open(&own)?);
        Ok(Log { dir: dir.into(), files, at: Mutex::new((at, w, len)) })
    }
    pub fn get(&self, k: &Key) -> Option<Vec<u8>> {
        let (f, o, n) = *self.at.lock().unwrap().0.get(k)?;
        let mut b = vec![0; 4 + k.0.len() + n as usize];
        read_at(&self.files[f], &mut b, o).ok()?;
        let crc = u32::from_le_bytes(b[..4].try_into().unwrap());
        let d = b.split_off(4 + k.0.len());
        (crc32c::crc32c(&d) == crc).then_some(d)
    }
    fn put(&self, k: &Key, d: &[u8]) -> std::io::Result<()> {
        let mut l = self.at.lock().unwrap();
        if l.0.contains_key(k) {
            return Ok(());
        }
        let mut r = Vec::with_capacity(18 + k.0.len() + d.len());
        r.extend((k.0.len() as u16).to_le_bytes());
        r.extend(k.1.to_le_bytes());
        r.extend((d.len() as u32).to_le_bytes());
        r.extend(crc32c::crc32c(d).to_le_bytes());
        r.extend(k.0.as_bytes());
        r.extend(d);
        l.1.write_all(&r)?;
        let (f, o) = (self.files.len() - 1, l.2);
        l.2 += r.len() as u64;
        l.0.insert(k.clone(), (f, o + 14, d.len() as u32));
        Ok(())
    }
}

#[derive(Default)]
struct Kept {
    mem: HashMap<Key, (Bytes, u64)>,
    bytes: usize,
    tick: u64,
    /// On their way in another thread.
    coming: std::collections::HashSet<Key>,
}
/// Chunks by name. Each one is fetched once, however many threads ask for it.
pub struct Chunks {
    pub files: Files,
    sizes: Mutex<HashMap<String, u64>>,
    kept: Mutex<Kept>,
    arrived: Condvar,
    budget: usize,
    pub log: Option<Log>,
    /// Names of all chunks used, when asked for.
    used: Mutex<Option<std::collections::BTreeSet<Key>>>,
}
/// Gives up claims when a fetch fails, so that other threads do not wait for ever.
struct Claim<'a>(&'a Chunks, Vec<Key>);
impl Drop for Claim<'_> {
    fn drop(&mut self) {
        let mut k = self.0.kept.lock().unwrap_or_else(|e| e.into_inner());
        for x in &self.1 {
            k.coming.remove(x);
        }
        drop(k);
        self.0.arrived.notify_all()
    }
}
impl Chunks {
    /// `watch` records which chunks are used.
    pub fn new(files: Files, sizes: HashMap<String, u64>, budget: usize, log: Option<Log>, watch: bool) -> Self {
        Chunks {
            files,
            sizes: Mutex::new(sizes),
            kept: Default::default(),
            arrived: Condvar::new(),
            budget,
            log,
            used: Mutex::new(watch.then(Default::default)),
        }
    }
    fn size(&self, f: &str) -> Result<u64, String> {
        if let Some(&n) = self.sizes.lock().unwrap().get(f) {
            return Ok(n);
        }
        let n = self.files.size(f)?;
        self.sizes.lock().unwrap().insert(f.into(), n);
        Ok(n)
    }
    pub fn watched(&self) -> std::collections::BTreeSet<Key> {
        self.used.lock().unwrap().take().unwrap_or_default()
    }
    /// The named blobs from memory, disk, another thread or the network. `locate` says where missing ones are.
    fn obtain(
        &self,
        keys: &[Key],
        locate: &dyn Fn(&[Key]) -> Result<Vec<Place>, String>,
    ) -> Result<Vec<Bytes>, String> {
        let mut out: Vec<Option<Bytes>> = vec![None; keys.len()];
        loop {
            let mut mine = vec![];
            {
                let mut k = self.kept.lock().unwrap();
                loop {
                    k.tick += 1;
                    let tick = k.tick;
                    let mut wait = false;
                    for (i, key) in keys.iter().enumerate().filter(|(i, _)| out[*i].is_none()).collect::<Vec<_>>() {
                        if let Some(x) = k.mem.get_mut(key) {
                            x.1 = tick;
                            out[i] = Some(x.0.clone())
                        } else if k.coming.contains(key) {
                            wait |= !mine.contains(key)
                        } else {
                            k.coming.insert(key.clone());
                            mine.push(key.clone())
                        }
                    }
                    if !mine.is_empty() || !wait {
                        break;
                    }
                    k = self.arrived.wait(k).unwrap()
                }
            }
            if mine.is_empty() {
                return Ok(out.into_iter().map(|x| x.unwrap()).collect());
            }
            let claim = Claim(self, mine);
            let mut got: Vec<(Key, Bytes)> = vec![];
            let mut need = vec![];
            for k in &claim.1 {
                match self.log.as_ref().and_then(|l| l.get(k)) {
                    Some(d) => got.push((k.clone(), Arc::new(d))),
                    None => need.push(k.clone()),
                }
            }
            if !need.is_empty() {
                let mut r = vec![];
                let mut here = vec![];
                for p in locate(&need)? {
                    match p {
                        Place::Range(f, a, n) => {
                            r.push((f, a, n));
                            here.push(None)
                        }
                        Place::Here(d) => here.push(Some(d)),
                    }
                }
                let mut sent = self.files.ranges(&r)?.into_iter();
                for (k, d) in need.into_iter().zip(here) {
                    let d = d.unwrap_or_else(|| sent.next().unwrap());
                    if let Some(l) = &self.log {
                        l.put(&k, &d).map_err(|e| format!("cannot write to {}: {e}", l.dir.display()))?
                    }
                    got.push((k, Arc::new(d)))
                }
            }
            let mut k = self.kept.lock().unwrap();
            let tick = k.tick;
            for (key, d) in got {
                for (i, x) in keys.iter().enumerate() {
                    if *x == key {
                        out[i] = Some(d.clone())
                    }
                }
                k.bytes += d.len() + 64;
                k.mem.insert(key, (d, tick));
            }
            if k.bytes > self.budget {
                // drop what was used longest ago
                let mut age: Vec<u64> = k.mem.values().map(|x| x.1).collect();
                age.sort_unstable();
                let old = age[age.len() / 2];
                k.mem.retain(|_, x| x.1 > old);
                k.bytes = k.mem.values().map(|x| x.0.len() + 64).sum()
            }
            drop(k);
            drop(claim)
        }
    }
    /// Compressed chunks of one array, checksum included. `file` names the shard; an absent chunk is empty.
    pub fn chunks(
        &self,
        array: &str,
        want: &[usize],
        per: usize,
        file: &dyn Fn(usize) -> String,
    ) -> Result<Vec<Bytes>, String> {
        const PAGE: usize = 256; // index entries read at once
        let name: Arc<str> = Arc::from(array);
        let keys: Vec<Key> = want.iter().map(|&c| (name.clone(), c as u64)).collect();
        if let Some(u) = self.used.lock().unwrap().as_mut() {
            u.extend(keys.iter().cloned())
        }
        let pages: Arc<str> = Arc::from(format!("#{array}"));
        let per_shard = per.div_ceil(PAGE); // pages
        let whole: Arc<str> = Arc::from(format!("@{array}"));
        let end = (per * 16 + 4) as u64;
        self.obtain(&keys, &|need| {
            // small shards have one key, large ones a key per page of their index
            let mut p: Vec<Key> = vec![];
            let mut of = vec![];
            for k in need {
                let (s, i) = (k.1 as usize / per, k.1 as usize % per);
                let key = if self.size(&file(s))? <= SMALL {
                    (whole.clone(), s as u64)
                } else {
                    (pages.clone(), (s * per_shard + i / PAGE) as u64)
                };
                if p.last() != Some(&key) {
                    p.push(key)
                }
                of.push(p.len() - 1)
            }
            let got = self.obtain(&p, &|need| {
                need.iter()
                    .map(|k| {
                        if k.0 == whole {
                            let f = file(k.1 as usize);
                            let n = self.size(&f)?;
                            return Ok(Place::Range(f, 0, n));
                        }
                        let (s, i) = (k.1 as usize / per_shard, k.1 as usize % per_shard * PAGE);
                        let f = file(s);
                        let from = self.size(&f)?.checked_sub(end).ok_or("damaged shard")? + i as u64 * 16;
                        Ok(Place::Range(f, from, (PAGE.min(per - i) * 16) as u64))
                    })
                    .collect()
            })?;
            need.iter()
                .zip(of)
                .map(|(k, j)| {
                    let (s, i) = (k.1 as usize / per, k.1 as usize % per);
                    let small = p[j].0 == whole;
                    let index = if small {
                        &got[j][got[j].len().checked_sub(end as usize).ok_or("damaged shard")?..]
                    } else {
                        &got[j][..]
                    };
                    let at = if small { i } else { i % PAGE } * 16;
                    let r = |o: usize| u64::from_le_bytes(index[at + o..at + o + 8].try_into().unwrap());
                    let (a, n) = (r(0), r(8));
                    Ok(match (a == u64::MAX, small) {
                        (true, _) => Place::Here(vec![]),
                        (_, false) => Place::Range(file(s), a, n),
                        _ => Place::Here(
                            got[j].get(a as usize..a.saturating_add(n) as usize).ok_or("damaged shard")?.to_vec(),
                        ),
                    })
                })
                .collect()
        })
    }
}

/// Reads a whole file behind a link from start to end, a few pieces ahead. Used to convert BAMs that stay in the cloud.
pub struct Tail {
    rx: std::sync::mpsc::Receiver<Result<Vec<u8>, String>>,
    buf: Vec<u8>,
    at: usize,
}
impl Tail {
    /// Also returns the size of the file.
    pub fn open(link: &str) -> Result<(Self, u64), String> {
        let h = Http::new(link, &Access::default());
        let piece = 2u64 << 20;
        let (first, size) = h.part("", 0, piece)?;
        let (tx, rx) = std::sync::mpsc::sync_channel(1);
        std::thread::spawn(move || {
            let mut a = first.len() as u64;
            if tx.send(Ok(first)).is_err() {
                return;
            }
            while a < size {
                let r = h.part("", a, piece.min(size - a)).map(|r| r.0);
                a += piece;
                let stop = r.is_err();
                if tx.send(r).is_err() || stop {
                    return;
                }
            }
        });
        Ok((Tail { rx, buf: vec![], at: 0 }, size))
    }
}
impl std::io::Read for Tail {
    fn read(&mut self, o: &mut [u8]) -> std::io::Result<usize> {
        if self.at == self.buf.len() {
            match self.rx.recv() {
                Ok(Ok(b)) => (self.buf, self.at) = (b, 0),
                Ok(Err(e)) => return Err(std::io::Error::other(e)),
                Err(_) => return Ok(0),
            }
        }
        let n = o.len().min(self.buf.len() - self.at);
        o[..n].copy_from_slice(&self.buf[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signature_matches_botocore() {
        // made with botocore.auth.SigV4Auth for the same request
        let a = Access {
            key: Some("AKIDEXAMPLE".into()),
            secret: Some("wJalrXUtnFEMI/K7MDENG+bPxRfiCYEXAMPLEKEY".into()),
            ..Default::default()
        };
        let h = sign("https://rats.s3.us-west-2.amazonaws.com/a/b.zarr/zarr.json", "us-west-2", &a, 1_798_070_400);
        assert_eq!(h[1].1, "20261224T000000Z");
        assert!(
            h[2].1.ends_with("Signature=36b46b0317bc4d42c6dd71127f940430c7f65cc1577f4fdab1e60c926cf9fae3"),
            "{}",
            h[2].1
        )
    }
}
