"""Stores in one zip file, signed links to them, S3 credentials, and how little is read when narrowing."""
import pickle
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest
import xarray as xr
from test_remote import same
from webserver import Server

import seqzarr

HERE = {"contig": "chr1", "pos": slice(9_000, 24_000)}
KINDS = {"default": {}, "exact": {"mode": "exact", "window": 7000}, "open": {"profile": "open"},
         "archive": {"profile": "archive", "window": 7000}}


@pytest.fixture(scope="module")
def stores(cohort, tmp_path_factory):
    d = tmp_path_factory.mktemp("packed")
    for name, kw in KINDS.items():
        seqzarr.convert(d / f"{name}.zarr", cohort["fasta"], cohort["bams"], **kw)
        seqzarr.pack(d / f"{name}.zarr", d / f"{name}.zarr.zip")
    return d


@pytest.fixture
def web(stores):
    server = Server(stores)
    yield server
    server.stop()


@pytest.mark.parametrize("name", KINDS)
def test_same_as_the_folder(stores, web, name):
    near = seqzarr.open(stores / f"{name}.zarr")
    far = seqzarr.open(f"{web.url}/{name}.zarr.zip")
    assert repr(far) and far._repr_html_() and len(far.seqzarr.info())
    assert len(web.log) == 1, "looking at the metadata takes one request"
    for ds in (far, seqzarr.open(stores / f"{name}.zarr.zip")):
        for f in (lambda d: d.sel(sample=["s02", "s07"], **HERE), lambda d: d.seqzarr.region("chr1:20,001-20,100"),
                  lambda d: d.sel(contig="*"), lambda d: d.sel(sample="s05").sel(contig="chr1").sel(pos=slice(None, 5000)),
                  lambda d: d):
            same(f(near), f(ds))
    for group in ("coverage", *(["alleles"] if name != "exact" else [])):
        want = seqzarr.open(stores / f"{name}.zarr", group)
        same(want, seqzarr.open(f"{web.url}/{name}.zarr.zip", group))


def test_signed_link(stores, web, tmp_path):
    web.token = "X-Amz-Signature=secret&X-Amz-Expires=60"
    ds = seqzarr.open(f"{web.url}/default.zarr.zip?{web.token}")
    want = seqzarr.open(stores / "default.zarr").sel(sample="s01", **HERE)
    same(want, ds.sel(sample="s01", **HERE))
    assert "secret" not in repr(ds) + str(ds.attrs) + str(ds.seqzarr.info())
    part = ds.sel(sample="s01", **HERE).seqzarr.download(tmp_path / "p.zarr", progress=False)
    same(want, part)
    assert "secret" not in str(part.attrs) + (tmp_path / "p.zarr/zarr.json").read_text()
    assert (pickle.loads(pickle.dumps(ds.sel(sample="s01", **HERE))).seq.values == want.seq.values).all()
    with pytest.raises(RuntimeError, match="expired") as e:
        seqzarr.open(f"{web.url}/default.zarr.zip?X-Amz-Signature=stale")
    assert "stale" not in str(e.value)
    with pytest.raises(RuntimeError, match="seqzarr.pack"):
        seqzarr.open(f"{web.url}/default.zarr?X-Amz-Signature=old")


def test_local_zip(stores, tmp_path):
    near = seqzarr.open(stores / "default.zarr").isel(read=slice(0, 500))
    same(near, xr.open_dataset(stores / "default.zarr.zip").isel(read=slice(0, 500)))  # found without naming the engine
    seqzarr.check(stores / "default.zarr.zip")
    for method in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED):  # what other zip programs write
        with zipfile.ZipFile(tmp_path / "x.zip", "w", method) as z:
            for f in (stores / "default.zarr").rglob("*"):
                z.write(f, Path("default.zarr") / f.relative_to(stores / "default.zarr"))
        if method == zipfile.ZIP_STORED:
            same(near, seqzarr.open(tmp_path / "x.zip").isel(read=slice(0, 500)))
        else:
            with pytest.raises(RuntimeError, match="compressed zip"):
                seqzarr.open(tmp_path / "x.zip")
    (tmp_path / "y.zip").write_bytes(b"no zip at all" * 100)
    with pytest.raises(RuntimeError, match="not a zip"):
        seqzarr.open(tmp_path / "y.zip")
    with pytest.raises(ValueError, match="must end in .zip"):
        seqzarr.pack(stores / "default.zarr", tmp_path / "x")


def test_pack_a_download(stores, tmp_path):
    ds = seqzarr.open(stores / "exact.zarr").sel(sample="s03")
    ds[["sequence"]].seqzarr.download(tmp_path / "p.zarr", progress=False)
    seqzarr.pack(tmp_path / "p.zarr", tmp_path / "p.zarr.zip")
    assert (seqzarr.open(tmp_path / "p.zarr.zip").sequence.values == ds.sequence.values).all()


def test_alignment_link_is_explained(web):
    with pytest.raises(RuntimeError, match="convert it"):
        seqzarr.open(f"{web.url}/rat.bam?X-Amz-Signature=x")


def test_narrowing_in_steps_reads_no_more_than_at_once(stores, web):
    cost = []
    for f in (lambda d: d.sel(sample="s05", **HERE), lambda d: d.sel(sample="s05").sel(contig="chr1").sel(pos=HERE["pos"]),
              lambda d: d.sel(sample="s05").sel(pos=HERE["pos"], contig="chr1")):
        web.log.clear()
        ds = seqzarr.open(f"{web.url}/exact.zarr")
        n = f(ds).sizes["read"]
        cost.append((n, web.bytes()))
    assert cost[0][0] and cost[0] == cost[1] == cost[2]


def test_two_layouts_share_a_cache_and_a_spool(stores, web, tmp_path):
    """The same reads in another profile have the same content ID, but not the same chunks."""
    for name in ("default", "open", "default"):
        want = seqzarr.open(stores / f"{name}.zarr").sel(HERE)
        same(want, seqzarr.open(f"{web.url}/{name}.zarr", cache_dir=tmp_path / "cache").sel(HERE))


@pytest.fixture
def bucket(stores, monkeypatch, tmp_path):
    boto3 = pytest.importorskip("boto3")
    server = pytest.importorskip("moto.server").ThreadedMotoServer(port=0)
    server.start()
    host, port = server.get_host_and_port()
    for k, v in {"AWS_ENDPOINT_URL": f"http://127.0.0.1:{port}", "AWS_DEFAULT_REGION": "us-west-2", "AWS_PROFILE": "lab",
                 "AWS_SHARED_CREDENTIALS_FILE": str(tmp_path / "aws")}.items():
        monkeypatch.setenv(k, v)
    (tmp_path / "aws").write_text("[lab]\naws_access_key_id = LABKEY\naws_secret_access_key = labsecret\n")
    monkeypatch.setattr("seqzarr.remote._session", None)
    s3 = boto3.client("s3")
    s3.create_bucket(Bucket="rats", CreateBucketConfiguration={"LocationConstraint": "us-west-2"})
    yield s3
    server.stop()


def test_private_bucket(stores, cohort, bucket, tmp_path):
    for f in [*(stores / "default.zarr").rglob("*"), stores / "default.zarr.zip"]:
        if f.is_file():
            bucket.upload_file(str(f), "rats", f"my data+1/{f.relative_to(stores).as_posix()}")
    want = seqzarr.open(stores / "default.zarr").sel(sample="s03", **HERE)
    for end in ("", ".zip"):
        ds = seqzarr.open(f"s3://rats/my data+1/default.zarr{end}")
        same(want, ds.sel(sample="s03", **HERE))
        assert b"labsecret" not in pickle.dumps(ds) and b"LABKEY" not in pickle.dumps(ds)
    link = bucket.generate_presigned_url("get_object", Params={"Bucket": "rats", "Key": "my data+1/default.zarr.zip"})
    same(want, seqzarr.open(link).sel(sample="s03", **HERE))
    for b in cohort["bams"][:2]:
        bucket.upload_file(str(b), "rats", f"bams/{Path(b).name}")
    seqzarr.convert(tmp_path / "b.zarr", cohort["fasta"], [f"s3://rats/bams/{Path(b).name}" for b in cohort["bams"][:2]])
    assert seqzarr.open(tmp_path / "b.zarr").seqzarr.samples == ["s00", "s01"]


def test_credentials_are_asked_for_again(stores, monkeypatch):
    """Temporary keys change during a session, so they are never fixed when a store is opened."""
    for name in ("AWS_ACCESS_KEY_ID", "AWS_SECRET_ACCESS_KEY", "AWS_SESSION_TOKEN", "AWS_PROFILE", "AWS_REGION", "AWS_DEFAULT_REGION"):
        monkeypatch.delenv(name, raising=False)  # keys of the person running the tests would be used first
    web = Server(stores.parent)
    for key in ("FIRST", "SECOND"):
        login = SimpleNamespace(access_key=key, secret_key="x", token="session")
        monkeypatch.setattr("seqzarr.remote._session", (SimpleNamespace(get_frozen_credentials=lambda: login), "eu-west-1"))
        web.signed.clear()
        if key == "FIRST":
            ds = seqzarr.open(f"s3://{stores.name}/default.zarr", storage_options={"endpoint": web.url})
        else:
            pickle.loads(pickle.dumps(ds)).mapq.values
        assert web.signed and all(f"Credential={key}/" in x and "/eu-west-1/s3/" in x for x in web.signed)
    web.stop()


@pytest.mark.parametrize("status", [301, 400])
def test_bucket_in_another_region(stores, status):
    web = Server(stores.parent)
    web.region, web.wrong_region = "eu-north-1", status
    ds = seqzarr.open(f"s3://{stores.name}/default.zarr", storage_options={
        "endpoint": web.url, "key": "a", "secret": "b", "region": "us-east-1"})
    same(seqzarr.open(stores / "default.zarr").sel(HERE), ds.sel(HERE))
    assert sum("/us-east-1/" in x for x in web.signed) == 1  # it learns the region once
    web.stop()
