//! Python bindings: chunk codecs for zarr-python and the virtual base matrix for xarray.
use crate::{codec::*, query::Rows, rans::*, store::Cohort};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods};
use pyo3::{prelude::*, types::PyBytes};
use rayon::prelude::*;
use std::{path::PathBuf, sync::Arc};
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
struct PyCohort(Arc<Cohort>);
impl PyCohort {
    /// Read rows from several ranges. Ranges closer than one chunk are read together, so that no chunk is decoded twice.
    fn many<T: Send + Sync + Copy>(&self, r: Vec<Rows>, f: impl Fn(usize, usize) -> Vec<T> + Sync) -> Vec<T> {
        let r: Vec<Rows> = r.into_iter().filter(|r| r.0 < r.1).collect();
        if r.len() == 1 {
            return f(r[0].0, r[0].1);
        }
        let groups: Vec<&[Rows]> = r.chunk_by(|x, y| y.0 - x.1 < crate::store::RC).collect();
        let read = |g: &&[Rows]| {
            let (a, b) = (g[0].0, g[g.len() - 1].1);
            let all = f(a, b);
            if g.len() == 1 {
                return all;
            }
            let w = all.len() / (b - a); // values per row
            g.iter().flat_map(|r| &all[(r.0 - a) * w..(r.1 - a) * w]).copied().collect()
        };
        groups.par_iter().map(read).collect::<Vec<_>>().concat()
    }
}
#[pymethods]
impl PyCohort {
    #[new]
    #[pyo3(signature = (path, fasta=None, original=false))]
    fn new(py: Python<'_>, path: PathBuf, fasta: Option<PathBuf>, original: bool) -> PyResult<Self> {
        guard(py, || {
            let mut c = Cohort::open(&path, fasta.as_deref());
            c.original = original;
            PyCohort(Arc::new(c))
        })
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
        let r = guard(py, || crate::counts::find(&self.0, &q, mismatches))?;
        let rf = &self.0.rf;
        Ok(r.into_iter()
            .map(|(p, rev, m, cover, full)| {
                let k = rf.start.partition_point(|&x| x <= p) - 1;
                (rf.names[k].clone(), p - rf.start[k], rev, m, cover, full)
            })
            .collect())
    }
    /// Columns for any number of row ranges, read in parallel and joined.
    fn seq<'p>(&self, py: Python<'p>, r: Vec<Rows>, l: usize) -> PyResult<Bound<'p, PyArray2<u8>>> {
        let n: usize = r.iter().map(|r| r.1 - r.0).sum();
        guard(py, || self.many(r, |a, b| self.0.seq_matrix(a, b, l)))?.into_pyarray(py).reshape([n, l])
    }
    fn ref_positions<'p>(&self, py: Python<'p>, r: Vec<Rows>, l: usize) -> PyResult<Bound<'p, PyArray2<i32>>> {
        let n: usize = r.iter().map(|r| r.1 - r.0).sum();
        guard(py, || self.many(r, |a, b| self.0.ref_positions(a, b, l)))?.into_pyarray(py).reshape([n, l])
    }
    fn positions<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<i32>>> {
        Ok(guard(py, || self.many(r, |a, b| self.0.place(a, b).0))?.into_pyarray(py))
    }
    fn flags<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<u16>>> {
        Ok(guard(py, || self.many(r, |a, b| self.0.place(a, b).1))?.into_pyarray(py))
    }
    fn mates<'p>(&self, py: Python<'p>, r: Vec<Rows>) -> PyResult<Bound<'p, PyArray1<u32>>> {
        Ok(guard(py, || self.many(r, |a, b| self.0.place(a, b).2))?.into_pyarray(py))
    }
    fn int_tag<'p>(&self, py: Python<'p>, r: Vec<Rows>, name: &str) -> PyResult<Bound<'p, PyArray1<i32>>> {
        Ok(guard(py, || self.many(r, |a, b| self.0.int_tag(name, a, b)))?.into_pyarray(py))
    }
    /// Bytes of a stored column.
    fn column<'p>(&self, py: Python<'p>, r: Vec<Rows>, path: &str) -> PyResult<Bound<'p, PyArray1<u8>>> {
        Ok(guard(py, || self.many(r, |a, b| self.0.z.read(path, a, b)))?.into_pyarray(py))
    }
    /// Base at genome offsets: the published one, or the cohort's most common one.
    fn bases_at<'p>(&self, py: Python<'p>, at: Vec<usize>, common: bool) -> PyResult<Bound<'p, PyArray1<u8>>> {
        let rf = &self.0.rf;
        let f = |&g: &usize| if common { rf.common(g) } else { rf.published(g) };
        Ok(guard(py, || at.par_iter().map(f).collect::<Vec<u8>>())?.into_pyarray(py))
    }
    /// Distinct CIGARs as text, and how much genome each one covers.
    fn cigars(&self) -> (Vec<String>, Vec<u32>) {
        let c = self.0.cigars();
        let text = |c: &Vec<u32>| String::from_utf8(crate::store::cigar_str(c)).unwrap();
        (c.iter().map(text).collect(), c.iter().map(|c| crate::bam::ref_span(c) as u32).collect())
    }
    fn find_rows(
        &self,
        py: Python<'_>,
        contig: usize,
        a: usize,
        b: usize,
        samples: Vec<usize>,
        overlap: bool,
    ) -> PyResult<Vec<Rows>> {
        guard(py, || self.0.find_rows(contig, a, b, &samples, overlap))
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
        let (x, y) = guard(py, || self.0.alleles(a, b, &samples, min_quality, min_mapq))?;
        let shape = [b - a, samples.len()];
        Ok((x.into_pyarray(py).reshape(shape)?, y.into_pyarray(py).reshape(shape)?))
    }
    fn export_bam(&self, py: Python<'_>, sample: usize, out: PathBuf) -> PyResult<()> {
        guard(py, || crate::bam::write(&out, &self.0.export(sample)))
    }
}
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run, m)?)?;
    m.add_function(wrap_pyfunction!(pack_enc, m)?)?;
    m.add_function(wrap_pyfunction!(pack_dec, m)?)?;
    m.add_function(wrap_pyfunction!(qual_enc, m)?)?;
    m.add_function(wrap_pyfunction!(qual_dec, m)?)?;
    m.add_function(wrap_pyfunction!(packfast_enc, m)?)?;
    m.add_function(wrap_pyfunction!(packfast_dec, m)?)?;
    m.add_class::<Tables>()?;
    m.add_class::<Prior>()?;
    m.add_class::<PyCohort>()
}
