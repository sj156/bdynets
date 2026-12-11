from pathlib import Path
import urllib.request
import zipfile
import hashlib
import subprocess
import sys
import json

ROOT=Path(r"D:\research\work\BDCN\divvy simulation")
runtime=ROOT/"runtime/python312-benchmark"
runtime.mkdir(exist_ok=True)
archive=runtime/"python-3.12.10-embed-amd64.zip"
url="https://www.python.org/ftp/python/3.12.10/python-3.12.10-embed-amd64.zip"
if not archive.exists():
    urllib.request.urlretrieve(url,archive)
assert hashlib.md5(archive.read_bytes()).hexdigest()=="fe8ef205f2e9c3ba44d0cf9954e1abd3"
if not (runtime/"python.exe").exists():
    with zipfile.ZipFile(archive) as z:z.extractall(runtime)
site=runtime/"site-packages";site.mkdir(exist_ok=True)
wheels=runtime/"wheels";wheels.mkdir(exist_ok=True)
subprocess.run([sys.executable,"-m","pip","download","--python-version","3.12",
    "--platform","win_amd64","--implementation","cp","--abi","cp312",
    "--only-binary=:all:","--dest",str(wheels),"numpy==2.2.6","pandas==2.2.3"],check=True)
for wheel in wheels.glob("*.whl"):
    with zipfile.ZipFile(wheel) as z:z.extractall(site)
(runtime/"python312._pth").write_text("python312.zip\n.\nsite-packages\n"+
    (ROOT/"runtime/torch28-cu128").as_posix()+"\nimport site\n",encoding="utf-8")
(runtime/"runtime_manifest.json").write_text(json.dumps(dict(python_source=url,
    archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
    wheels={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in wheels.glob("*.whl")},
    torch_source=str(ROOT/"runtime/torch28-cu128")),indent=2),encoding="utf-8")
subprocess.run([str(runtime/"python.exe"),"-c",
    "import torch,numpy,pandas,sys;print(sys.version);print(torch.__version__,numpy.__version__,pandas.__version__);print(torch.tensor([1.,2.]).sum())"],check=True)
