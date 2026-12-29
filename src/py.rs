//! Python bindings: chunk codecs for zarr-python and the virtual base matrix for xarray.
use crate::{codec::*, joined::Joined, proteins::Proteins, query::Rows, rans::*, remote::*, zarr::Reader};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods};
use pyo3::{prelude::*, types::PyBytes};
use std::{collections::HashMap, path::PathBuf, sync::Arc};

/// Run Rust code without the GIL and turn a panic into a Python RuntimeError.
fn guard<T: Send>(py: Python<'_>, f: impl FnOnce() -> T + Send) -> PyResult<T> {
    use std::sync::Mutex;
    static MESSAGE: Mutex<Option<String>> = Mutex::new(None);
    static HOOK: std::sync::Once = std::sync::Once::new();
    HOOK.call_once(|| {
        std::panic::set_hook(Box::new(|p| {
            let m = p.payload();
            let m = m.downcast_ref::<String>().cloned().or(m.downcast_ref::<&str>().map(|s| s.to_string()));
            // keep the first message: later ones only say that a worker stopped
            if let Ok(mut k) = MESSAGE.lock() {
                k.get_or_insert(m.unwrap_or("failed".into()));
            }
        }))
    });
    if let Ok(mut k) = MESSAGE.lock() {
        *k = None
    }
    py.detach(|| std::panic::catch_unwind(std::panic::AssertUnwindSafe(f))).map_err(|_| {
        let m = MESSAGE.lock().ok().and_then(|mut k| k.take());
        pyo3::exceptions::PyRuntimeError::new_err(m.unwrap_or("failed".into()))
    })
}
/// The command line, for `seqzarr` on the shell and for the functions in seqzarr.api.
#[pyfunction]
fn run(py: Python<'_>, args: Vec<String>) -> PyResult<i32> {
    guard(py, || crate::cli::run(&args))
}
/// What is known about each genome that is kept under a name, as JSON.
#[pyfunction]
fn genomes(py: Python<'_>) -> PyResult<String> {
    guard(py, || serde_json::Value::from(crate::genomes::list()).to_string())
}
/// For each FASTQ file the share of its 21-mers found in each genome, best first.
#[pyfunction]
fn guess_genome(py: Python<'_>, files: Vec<PathBuf>) -> PyResult<Vec<Vec<(String, f64)>>> {
    guard(py, || {
        let marks = crate::genomes::marks();
        files.iter().map(|f| crate::genomes::compare(f, &marks).0).collect()
    })
}
/// The shared quality models of a store as (array name, id, alphabet, bytes). Opens links and packed stores too.
#[pyfunction]
#[pyo3(signature = (path, options=None))]
#[allow(clippy::type_complexity)]
fn models<'p>(
    py: Python<'p>,
    path: PathBuf,
    options: Option<HashMap<String, String>>,
) -> PyResult<Vec<(String, String, Vec<u8>, Bound<'p, PyBytes>)>> {
    let a = access(options);
    let found = guard(py, || {
        let mut z = Reader::open_with(&path, &a, None);
        let mut all = z.batches();
        all.insert(0, z);
        let one = |z: &Reader, n: &str| {
            let at = &z.arr(n)["attributes"];
            let id = at["id"].as_str().expect("model without an id").to_string();
            let alphabet = at["alphabet"].as_array().expect("model without an alphabet");
            (
                format!("{}{n}", z.inside),
                id,
                alphabet.iter().map(|x| x.as_u64().unwrap() as u8).collect::<Vec<u8>>(),
                z.all(n),
            )
        };
        let names = ["models/qual_prior", "models/qual_fast"];
        all.iter()
            .flat_map(|z| names.map(|n| (z, n)))
            .filter(|x| x.0.has(x.1))
            .map(|x| one(x.0, x.1))
            .collect::<Vec<_>>()
    })?;
    Ok(found.into_iter().map(|(n, id, a, b)| (n, id, a, PyBytes::new(py, &b))).collect())
}
#[pyfunction]
fn pack_enc<'p>(py: Python<'p>, d: &[u8], w: usize) -> Bound<'p, PyBytes> {
    let o = py.detach(|| pack_encode(d, w));
    PyBytes::new(py, &o)
}
#[pyfunction]
fn pack_dec<'p>(py: Python<'p>, d: &[u8], w: usize, n: usize) -> Bound<'p, PyArray1<u8>> {
    py.detach(|| pack_decode(d, w, n)).into_pyarray(py)
}
#[pyclass(frozen)]
struct Prior(QualPrior, Vec<u8>);
#[pymethods]
impl Prior {
    #[new]
    fn new(b: &[u8], alphabet: Vec<u8>) -> Self {
        Prior(QualPrior::from_bytes(b), alphabet)
    }
}
#[pyfunction]
#[pyo3(signature = (d, l, prior=None))]
fn qual_enc<'p>(py: Python<'p>, d: &[u8], l: usize, prior: Option<Py<Prior>>) -> Bound<'p, PyBytes> {
    let o = py.detach(|| {
        let p = prior.as_ref().map(|p| p.get());
        qual_encode(d, l, p.map(|p| (&p.0, &p.1[..])))
    });
    PyBytes::new(py, &o)
}
#[pyfunction]
#[pyo3(signature = (d, l, rows, prior=None))]
fn qual_dec<'p>(py: Python<'p>, d: &[u8], l: usize, rows: usize, prior: Option<Py<Prior>>) -> Bound<'p, PyArray2<u8>> {
    py.detach(|| qual_decode(d, l, rows, prior.as_ref().map(|p| &p.get().0)))
        .into_pyarray(py)
        .reshape([rows, l])
        .unwrap()
}
#[pyfunction]
fn packfast_enc<'p>(py: Python<'p>, d: &[u8], w: usize) -> Bound<'p, PyBytes> {
    let o = py.detach(|| pack_fast(d, w));
    PyBytes::new(py, &o)
}
#[pyfunction]
fn packfast_dec<'p>(py: Python<'p>, d: &[u8], w: usize, n: usize) -> Bound<'p, PyArray1<u8>> {
    py.detach(|| unpack_fast(d, w, n)).into_pyarray(py)
}
#[pyclass(frozen)]
struct Tables(Fast);
#[pymethods]
impl Tables {
    #[new]
    fn new(b: &[u8], alphabet: Vec<u8>) -> Self {
        Tables(Fast::from_bytes(b, alphabet))
    }
    fn enc<'p>(&self, py: Python<'p>, d: &[u8], l: usize) -> Bound<'p, PyBytes> {
        let o = py.detach(|| self.0.encode(d, l));
        PyBytes::new(py, &o)
    }
    fn dec<'p>(&self, py: Python<'p>, d: &[u8], l: usize, rows: usize) -> Bound<'p, PyArray2<u8>> {
        py.detach(|| self.0.decode(d, l, rows)).into_pyarray(py).reshape([rows, l]).unwrap()
    }
}
#[pyclass(frozen, name = "Cohort")]
struct PyCohort(Arc<Joined>);
#[pymethods]
impl PyCohort {
    #[new]
    #[pyo3(signature = (path, fasta=None, options=None))]
    fn new(
        py: Python<'_>,
        path: PathBuf,
        fasta: Option<PathBuf>,
        options: Option<HashMap<String, String>>,
    ) -> PyResult<Self> {
        let a = access(options);
        guard(py, || PyCohort(Arc::new(Joined::from_reader(Reader::open_with(&path, &a, None), fasta.as_deref()))))
    }
    /// The same store with error corrections undone. Shares everything that is loaded already.
    fn as_sequenced(&self) -> Self {
        PyCohort(Arc::new((*self.0).clone().original(true)))
    }
    /// The root metadata as JSON text, and facts about all batches together.
    fn meta(&self) -> (String, String) {
        (self.0.parts[0].z.meta.to_string(), self.0.facts().to_string())
    }
    /// BAM header of one sample, by number.
    fn header(&self, py: Python, sample: usize) -> PyResult<String> {
        let c = &self.0;
        guard(py, || c.run(|| c.header(sample).0))
    }
    /// Requests and bytes received so far; None for a local store.
    fn traffic(&self) -> Option<(u64, u64)> {
        use std::sync::atomic::Ordering::Relaxed;
        let h = self.0.parts[0].z.far.as_ref()?.files.web()?;
        Some((h.requests.load(Relaxed), h.bytes.load(Relaxed)))
    }
    fn cell_rows(&self, py: Python<'_>, windows: Vec<usize>, samples: Vec<usize>) -> PyResult<Vec<Rows>> {
        guard(py, || self.0.run(|| self.0.cell_rows(&windows, &samples)))
    }
    /// Window and sample number of every row.
    #[allow(clippy::type_complexity)]
    fn locate<'p>(
        &self,
        py: Python<'p>,
        r: Vec<Rows>,
    ) -> PyResult<(Bound<'p, PyArray1<u32>>, Bound<'p, PyArray1<u32>>)> {
        let (w, s) = guard(py, || self.0.run(|| self.0.locate(&r)))?;
        Ok((w.into_pyarray(py), s.into_pyarray(py)))
    }
    /// [window, sample] number of reads.
    fn n_reads<'p>(&self, py: Python<'p>, windows: Vec<usize>) -> PyResult<Bound<'p, PyArray2<i64>>> {
        let c = &self.0;
        let n = windows.len();
        let v = guard(py, || c.run(|| c.depth(&windows)))?;
        v.into_pyarray(py).reshape([n, c.samples.len()])
    }
    #[allow(clippy::type_complexity)]
    fn estimate(
        &self,
        py: Python<'_>,
        r: Vec<Rows>,
        columns: Vec<String>,
    ) -> PyResult<Option<Vec<(String, Vec<(String, u64)>)>>> {
        guard(py, || self.0.run(|| self.0.estimate(&r, &columns)))
    }
    fn export_rows(&self, py: Python<'_>, r: Vec<Rows>, sample: usize, out: PathBuf) -> PyResult<()> {
        guard(py, || self.0.run(|| self.0.export_rows(&r, sample, &out)))
    }
    /// Places where a sequence occurs: (contig, 0-based position, reverse strand, mismatches, reads covering it per
    /// sample, reads matching it fully per sample).
    #[allow(clippy::type_complexity)]
    fn find(
        &self,
        py: Python<'_>,
        sequence: &str,
        mismatches: u32,
    ) -> PyResult<Vec<(String, usize, bool, u32, Vec<u32>, Vec<u32>)>> {
        let q: Option<Vec<u8>> =
            sequence.bytes().map(|b| b"acgt".iter().position(|&x| x == b | 32).map(|x| x as u8)).collect();
        let q = q.ok_or_else(|| pyo3::exceptions::PyValueError::new_err("the sequence may hold only A, C, G and T"))?;
        let r = guard(py, || self.0.run(|| crate::counts::find(&self.0, &q, mismatches)))?;
        let rf = &self.0.parts[0].rf;
        Ok(r.into_iter()
            .map(|(p, rev, m, cover, full)| {
                let k = rf.start.partition_point(|&x| x <= p) - 1;
                (rf.names[k].clone(), p - rf.start[k], rev, m, cover, full)
            })
            .collect())
    }
    /// Bases that stand for several possible ones, other than N: place among the given rows, offset in sequencing order,
    /// and one bit for each of A, C, G and T.
    #[allow(clippy::type_complexity)]
    fn ambiguous(&self, py: Python<'_>, r: Vec<Rows>) -> PyResult<Vec<(usize, u16, u8)>> {
        guard(py, || self.0.run(|| self.0.unsure(&r)))
    }
    /// Columns for any number of row ranges, read in parallel and joined.
    fn seq<'p>(&self, py: Python<'p>, r: Vec<Rows>, l: usize) -> PyResult<Bound<'p, PyArray2<u8>>> {
        let n: usize = r.iter().map(|r| r.1 - r.0).sum();
        guard(py, || self.0.run(|| self.0.many(&r, |c, a, b| c.seq_matrix(a, b, l))))?.into_pyarray(py).reshape([n, l])
    }
    fn ref_positions<'p>(&self, py: Python<'p>, r: Vec<Rows>, l: usize) -> PyResult<Bound<'p, PyArray2<i32>>> {
        let n: usize = r.iter().map(|r| r.1 - r.0).sum();
        guard(py, || self.0.run(|| self.0.many(&r, |c, a, b| c.ref_positions(a, b, l))))?
            .into_pyarray(py)
            .reshape([n, l])
    }
    fn positions<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<i32>>> {
        Ok(guard(py, || self.0.run(|| self.0.many(&r, |c, a, b| c.place(a, b).0)))?.into_pyarray(py))
    }
    fn flags<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<u16>>> {
        Ok(guard(py, || self.0.run(|| self.0.many(&r, |c, a, b| c.place(a, b).1)))?.into_pyarray(py))
    }
    fn mates<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<u32>>> {
        Ok(guard(py, || self.0.run(|| self.0.many(&r, |c, a, b| c.place(a, b).2)))?.into_pyarray(py))
    }
    fn int_tag<'p>(&self, py: Python<'p>, r: Vec<Rows>, name: &str) -> PyResult<Bound<'p, PyArray1<i32>>> {
        Ok(guard(py, || self.0.run(|| self.0.many(&r, |c, a, b| c.int_tag(name, a, b))))?.into_pyarray(py))
    }
    /// Bytes of a stored column.
    fn column<'p>(&self, py: Python<'p>, r: Vec<Rows>, path: &str) -> PyResult<Bound<'p, PyArray1<u8>>> {
        Ok(guard(py, || self.0.run(|| self.0.column(path, &r)))?.into_pyarray(py))
    }
    /// Genome offset and second base of every variable site.
    #[allow(clippy::type_complexity)]
    fn sites<'p>(&self, py: Python<'p>) -> PyResult<(Bound<'p, PyArray1<i64>>, Bound<'p, PyArray1<u8>>)> {
        let k = guard(py, || self.0.run(|| self.0.sites()))?;
        let at: Vec<i64> = k.at.iter().map(|&x| x as i64).collect();
        Ok((at.into_pyarray(py), k.second.clone().into_pyarray(py)))
    }
    /// Base at variable sites, given as ranges of site numbers: the published one, or the cohort's most common one.
    fn site_bases<'p>(&self, py: Python<'p>, at: Vec<Rows>, common: bool) -> PyResult<Bound<'p, PyArray1<u8>>> {
        let one = |r: &Rows| self.0.site_bases(r.0, r.1, common);
        Ok(guard(py, || self.0.run(|| at.iter().flat_map(one).collect::<Vec<u8>>()))?.into_pyarray(py))
    }
    /// Distinct CIGARs as text, and how much genome each one covers.
    fn cigars(&self) -> (Vec<String>, Vec<u32>) {
        let c: Vec<_> = self.0.cigars().collect();
        let text = |c: &Vec<u32>| String::from_utf8(crate::store::cigar_str(c)).unwrap();
        (c.iter().map(|c| text(c)).collect(), c.iter().map(|c| crate::bam::ref_span(c) as u32).collect())
    }
    #[pyo3(signature = (contigs, pos, samples, overlap, within))]
    fn select(
        &self,
        py: Python<'_>,
        contigs: Vec<usize>,
        pos: Option<Rows>,
        samples: Vec<usize>,
        overlap: bool,
        within: Vec<Rows>,
    ) -> PyResult<Vec<Rows>> {
        guard(py, || self.0.run(|| self.0.select(&contigs, pos, &samples, overlap, &within)))
    }
    fn contigs_of_rows(&self, py: Python<'_>, within: Vec<Rows>) -> PyResult<Vec<usize>> {
        guard(py, || self.0.run(|| self.0.contigs_of_rows(&within)))
    }
    /// [site, sample] counts of the common and the second base.
    #[allow(clippy::type_complexity)]
    fn alleles<'p>(
        &self,
        py: Python<'p>,
        a: usize,
        b: usize,
        samples: Vec<usize>,
        min_quality: u8,
        min_mapq: u8,
    ) -> PyResult<(Bound<'p, PyArray2<u16>>, Bound<'p, PyArray2<u16>>)> {
        let (x, y) = guard(py, || self.0.run(|| self.0.alleles(a, b, &samples, min_quality, min_mapq)))?;
        let shape = [b - a, samples.len()];
        Ok((x.into_pyarray(py).reshape(shape)?, y.into_pyarray(py).reshape(shape)?))
    }
    fn export_bam(&self, py: Python<'_>, sample: usize, out: PathBuf) -> PyResult<()> {
        guard(py, || crate::bam::write(&out, &self.0.export(sample)))
    }
}
#[pyclass(frozen, name = "Proteins")]
struct PyProteins(Proteins);
#[pymethods]
impl PyProteins {
    #[new]
    #[pyo3(signature = (path, options=None))]
    fn new(py: Python<'_>, path: PathBuf, options: Option<HashMap<String, String>>) -> PyResult<Self> {
        let a = access(options);
        guard(py, || PyProteins(Proteins::from_reader(&Reader::open_with(&path, &a, None))))
    }
    /// Attributes of the proteins as JSON text.
    fn meta(&self) -> String {
        self.0.z.meta["attributes"]["seqzarr"].to_string()
    }
    fn ids(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        guard(py, || self.0.z.run(|| self.0.ids()))
    }
    fn lengths<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<u32>>> {
        let get = || r.iter().flat_map(|r| self.0.z.u32s("length", r.0, r.1)).collect::<Vec<u32>>();
        Ok(guard(py, || self.0.z.run(get))?.into_pyarray(py))
    }
    fn sequences(&self, py: Python<'_>, r: Vec<Rows>) -> PyResult<Vec<String>> {
        guard(py, || self.0.z.run(|| self.0.sequences(&r)))
    }
    fn descriptions(&self, py: Python<'_>, r: Vec<Rows>) -> PyResult<Vec<String>> {
        guard(py, || self.0.z.run(|| self.0.descriptions(&r)))
    }
    /// Places of an exact peptide as (protein, offset).
    fn find(&self, py: Python<'_>, peptide: &str) -> PyResult<Vec<Rows>> {
        guard(py, || self.0.z.run(|| self.0.find(peptide.as_bytes())))
    }
}
fn access(o: Option<HashMap<String, String>>) -> Access {
    let mut o = o.unwrap_or_default();
    let mut a = Access {
        key: o.remove("key"),
        secret: o.remove("secret"),
        token: o.remove("token"),
        region: o.remove("region"),
        endpoint: o.remove("endpoint"),
        cache_dir: o.remove("cache_dir").map(|x| x.into()),
        cache_bytes: o.remove("cache_bytes").and_then(|x| x.parse().ok()),
        ..Default::default()
    };
    a.headers = o.into_iter().filter_map(|(k, v)| Some((k.strip_prefix("header:")?.to_string(), v))).collect();
    a
}
/// Set the function that gives current AWS credentials: (key, secret, token, region), or None. It can be set once.
#[pyfunction]
fn set_credentials(f: Py<PyAny>) {
    let _ = PROVIDER.set(Box::new(move || {
        Python::attach(|py| f.call0(py).and_then(|x| x.extract::<Option<Login>>(py)))
            .unwrap_or_else(|e| panic!("AWS credentials: {e}"))
    }));
}
/// Save rows of a store as a smaller store; see selection::save. `progress(done, total)` is called now and then.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (path, fasta, options, rows, columns, bam, out, progress=None))]
fn save_rows(
    py: Python<'_>,
    path: PathBuf,
    fasta: Option<PathBuf>,
    options: Option<HashMap<String, String>>,
    rows: Vec<Rows>,
    columns: Vec<String>,
    bam: bool,
    out: PathBuf,
    progress: Option<Py<PyAny>>,
) -> PyResult<u64> {
    let a = access(options);
    let tell = |x: usize, n: usize| {
        if let Some(f) = &progress {
            Python::attach(|py| f.call1(py, (x, n)).map(drop)).unwrap_or_else(|e| panic!("stopped: {e}"))
        }
    };
    guard(py, || crate::selection::save(&path, fasta.as_deref(), &a, &rows, &columns, bam, &out, tell))
}
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run, m)?)?;
    m.add_function(wrap_pyfunction!(genomes, m)?)?;
    m.add_function(wrap_pyfunction!(guess_genome, m)?)?;
    m.add_function(wrap_pyfunction!(save_rows, m)?)?;
    m.add_function(wrap_pyfunction!(set_credentials, m)?)?;
    m.add_function(wrap_pyfunction!(pack_enc, m)?)?;
    m.add_function(wrap_pyfunction!(pack_dec, m)?)?;
    m.add_function(wrap_pyfunction!(qual_enc, m)?)?;
    m.add_function(wrap_pyfunction!(qual_dec, m)?)?;
    m.add_function(wrap_pyfunction!(models, m)?)?;
    m.add_function(wrap_pyfunction!(packfast_enc, m)?)?;
    m.add_function(wrap_pyfunction!(packfast_dec, m)?)?;
    m.add_class::<Tables>()?;
    m.add_class::<Prior>()?;
    m.add_class::<PyProteins>()?;
    m.add_class::<PyCohort>()
}
