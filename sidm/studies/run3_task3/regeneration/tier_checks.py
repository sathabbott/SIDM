# -----------------------------------------------------------------------------
# tier_checks.py
# Read event IDs, checksums and framework report counts for verified MC pairs.
# -----------------------------------------------------------------------------
import re
import shlex
import subprocess
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET
import zlib

import uproot


def run(command, **kwargs):
    """Run one command with its combined output available when a check fails."""
    proc = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, **kwargs)
    if proc.returncode:
        raise RuntimeError(f"{command[0]} failed ({proc.returncode}): {proc.stdout[-2200:]}")
    return proc.stdout


def flat_ids(path):
    """Read the three identification columns and require one row per event key."""
    with uproot.open(path, timeout=60) as root:
        keys = root["Events"].arrays(["run","luminosityBlock","event"],library="np")
        ids = sorted(zip(*(keys[k].astype(int).tolist() for k in ("run","luminosityBlock","event"))))
        assert len(set(ids)) == len(ids) == root["Events"].num_entries
        return ids


def edm_ids(url):
    """List event IDs from the native EDM index using CMSSW 16, without reading detector data."""
    command = ("source /cvmfs/cms.cern.ch/cmsset_default.sh && export SCRAM_ARCH=el8_amd64_gcc13 && "
               "cd /cvmfs/cms.cern.ch/el8_amd64_gcc13/cms/cmssw/CMSSW_16_0_10/src && "
               'eval "$(scram runtime -sh)" && edmFileUtil -e -f '+shlex.quote(url))
    output = run(["cmssw-el8", "--", command],timeout=180)
    ids = sorted(tuple(map(int,m.groups())) for m in re.finditer(
        r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+\d+[ \t]*$",output,re.MULTILINE))
    count = re.search(r"\(\d+ runs?, \d+ lumis?, (\d+) events?, (\d+) bytes\)",output)
    if not count or not len(set(ids)) == len(ids) == int(count[1]):
        raise ValueError(f"Could not verify EDM index for {url}: {output[:500]}")
    return ids, int(count[2])


def checksum(url):
    """Read the size and Adler-32 from the target filesystem."""
    remote=urlsplit(url)
    path="/"+remote.path.lstrip("/")
    host="root://"+remote.netloc
    stat=run(["xrdfs",host,"stat",path],timeout=45)
    check=run(["xrdfs",host,"query","checksum",path],timeout=45).split()
    assert check[0].lower()=="adler32"
    return int(re.search(r"Size:\s*(\d+)",stat)[1]),f"{int(check[1],16):08x}"


def verify_product(row, source, report):
    """Return event counts and source size after checking one campaign product."""
    job_report = ET.parse(report).getroot()
    errors = job_report.findall("./FrameworkError")
    read = sum(int(element.text) for element in job_report.findall("./InputFile/EventsRead"))
    written = sum(int(element.text) for element in job_report.findall("./File/TotalEvents"))
    with uproot.open(source) as local:
        events = local["Events"].num_entries
    size = source.stat().st_size
    if errors or size <= 0 or not int(row["expected"]) == read == written == events:
        raise ValueError(
            f"{row['tag']} expected {row['expected']} events, framework read {read} and wrote {written}, "
            f"ROOT contains {events}, bytes {size}, framework errors {len(errors)}"
        )
    checksum = zlib.adler32(source.read_bytes())
    return read, written, events, size, checksum
