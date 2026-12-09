#!/usr/bin/env python3

import argparse
import os
import sys
from pathlib import Path

from coffea import processor
import coffea.util

# Make sure parent of sidm/ is importable
repo_parent = Path.cwd()
if str(repo_parent) not in sys.path:
    sys.path.insert(0, str(repo_parent))

from sidm import BASE_DIR
from sidm.tools import sidm_processor
from sidm.tools import utilities
from sidm.tools import llpnanoaodschema

NTUPLE_DIR = Path(BASE_DIR) / "configs" / "ntuples"


def read_filelist(path):
    with open(path) as f:
        return [
            line.strip()
            for line in f
            if line.strip() and not line.strip().startswith("#")
        ]


def store_path(url):
    """/store/... part of a file URL, so xcache and cmseos URLs compare equal"""
    return url[url.index("/store/"):] if "/store/" in url else url


def sample_metadata(sample, files):
    """Resolve metadata for the requested files using their production directories."""
    import yaml
    paths = [store_path(f) for f in files]
    matches = {path: [] for path in paths}
    for cfg in sorted(NTUPLE_DIR.glob("*.yaml")):
        with open(cfg) as f:
            menu = yaml.load(f, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader)) or {}
        for version, locations in menu.items():
            entry = (locations.get("samples") or {}).get(sample)
            if not isinstance(entry, dict):
                continue
            prefix = locations["path"] + entry["path"]
            directory = store_path(prefix).rstrip("/") + "/"
            listed = {store_path(prefix + f) for f in entry.get("files", [])}
            metadata = {
                "skim_factor": entry.get("skim_factor", 1.0),
                "is_data": entry.get("is_data", False) or cfg.name.startswith("data"),
                "year": entry.get("year", "2018"),
                "production": utilities.get_production(cfg.name),
                "ntuple_format": locations.get("ntuple_format", version),
            }
            for path in matches:
                if path in listed or path.startswith(directory):
                    rank = (path in listed, len(directory))
                    matches[path].append((rank, metadata, f"{cfg.name}:{version}"))

    selected = []
    for path in paths:
        candidates = matches[path]
        if not candidates:
            selected.append((None, None))
            continue
        best = max(rank for rank, _, _ in candidates)
        choices = [(meta, source) for rank, meta, source in candidates if rank == best]
        if len({utilities.is_exonanoaod(meta["ntuple_format"], path) for meta, _ in choices}) > 1:
            raise ValueError(f"Ambiguous production format for {path} in overlapping catalogs")
        selected.append(choices[0])

    formats = {utilities.is_exonanoaod((meta or {}).get("ntuple_format", ""), path)
               for path, (meta, _) in zip(paths, selected)}
    if len(formats) > 1:
        raise ValueError("Split EXONanoAOD and other production formats into separate jobs.")
    if formats == {True}:
        # Some central LFNs identify EXONano even without a catalog entry.
        # Carry the common format to every chunk, including private EXONanoAOD files.
        for meta, source in selected:
            if meta is not None:
                if not utilities.is_exonanoaod(meta["ntuple_format"]):
                    meta["ntuple_format"] = "EXONanoAOD"
                return meta, source
    return selected[0]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--filelist", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--treename", default="Events")
    parser.add_argument("--chunksize", type=int, default=50_000)
    parser.add_argument("--workers", type=int, default=1)

    parser.add_argument("--channels", default="base")
    parser.add_argument("--hist-collections", default="muon_base")
    parser.add_argument("--unweighted-hist", action="store_true")
    parser.add_argument(
        "--corrections", default="default",
        help="standard corrections to apply (sidm/configs/corrections.yaml): 'default' for "
             "the config's default list (the default), a comma-separated list of names, or "
             "'none' for the plain genWeight")
    parser.add_argument("--syst-hists", action="store_true",
                        help="add a syst axis with the weight variations to every histogram")
    parser.add_argument(
        "--monitor-corrections", default="",
        help="corrections to evaluate without applying them (comma-separated); they add "
             "with_<name> weight categories. Empty or 'none' for none.")
    parser.add_argument(
        "--selections-cfg", default="configs/selections.yaml",
        help="selections file the channels are read from, relative to sidm/ "
             "(SidmProcessor's selections_cfg)")
    parser.add_argument(
        "--electron-id", choices=("default", "fall17v2_wpl"), default="default",
        help="use the per-year electron ID or explicitly request Fall17V2 WPL")
    parser.add_argument(
        "--allow-data", action="store_true",
        help="process collision data. Off by default because the analysis is blinded: "
             "a chunk whose files are data stops before anything is read.")

    parser.add_argument("--trace-pileup", action="store_true",
                        help="trace paired 2024 simulation events and ABCD coordinates")
    parser.add_argument("--trace-cutflow-events", action="store_true",
                        help="trace event weights at each cumulative cut; implies --trace-pileup")
    args = parser.parse_args()
    trace_pileup = args.trace_pileup or args.trace_cutflow_events

    files = read_filelist(args.filelist)
    # SidmProcessor.process reads events.metadata["is_data"] / ["skim_factor"] /
    # ["year"] without .get() defaults, so a bare {sample: files} fileset crashes
    # with KeyError. Take them from the location YAML the filelist was built
    # from: the skim factor sets the normalisation of the skimmed backgrounds.
    metadata, source = sample_metadata(args.sample, files)
    if metadata is None:
        print(f"WARNING: no location YAML lists {args.sample} with these files; "
              "using MC defaults (skim_factor 1, year 2018)")
        metadata = {"is_data": False, "skim_factor": 1.0, "year": "2018"}
    looks_like_data = metadata["is_data"] or any("/SIDM/Data/" in f for f in files)
    if looks_like_data and not args.allow_data:
        sys.exit(f"ERROR: {args.sample} is collision data ({source or 'a /SIDM/Data/ path'}). "
                 "The analysis is blinded; pass --allow-data to process it on purpose.")
    if trace_pileup and (looks_like_data or args.allow_data):
        sys.exit("ERROR: Paired event tracing is restricted to 2024 simulation.")
    print("Sample metadata:", metadata, "from", source)
    fileset = {args.sample: {"files": files, "metadata": metadata}}

    print("Repo parent:", repo_parent)
    print("Sample:", args.sample)
    print("Number of files:", len(files))
    print("Selections:", args.selections_cfg)
    print("Electron ID:", args.electron_id)
    print("Files:")
    for f in files:
        print("  ", f)

    runner = processor.Runner(
        executor=processor.FuturesExecutor(workers=args.workers),
        schema=llpnanoaodschema.LLPNanoAODSchema,
        skipbadfiles=True,
        chunksize=args.chunksize,
    )

    channels = [x.strip() for x in args.channels.split(",") if x.strip()]
    hist_collections = [x.strip() for x in args.hist_collections.split(",") if x.strip()]
    if args.corrections.strip() == "default":
        corrections = True
    elif args.corrections.strip() in ("none", ""):
        corrections = None
    else:
        corrections = [x.strip() for x in args.corrections.split(",") if x.strip()]
    monitored = [x.strip() for x in args.monitor_corrections.split(",")
                 if x.strip() and x.strip() != "none"]

    p = sidm_processor.SidmProcessor(
        channels,
        hist_collections,
        unweighted_hist=args.unweighted_hist,
        corrections=corrections,
        syst_hists=args.syst_hists,
        monitor_corrections=monitored or None,
        selections_cfg=args.selections_cfg,
        electron_id=args.electron_id,
    )

    if trace_pileup:
        from sidm.studies.run3_task3.paired.trace_pileup import attach
        attach(p, metadata, source)
        p.trace_cutflow_events = args.trace_cutflow_events

    try:
        output = runner.run(
            fileset,
            treename=args.treename,
            processor_instance=p,
        )
    except TypeError as e:
        # coffea's Runner unpacks the executor result without guarding the empty case:
        # when every file in this chunk has 0 events (legitimate after a skim), the
        # preprocessing produces zero work items, the executor returns None, and
        # `wrapped_out, e = executor(...)` raises "cannot unpack non-iterable NoneType
        # object". That is not a failure of this chunk -- it simply has nothing to
        # process -- so emit a valid EMPTY output (the additive identity for the merge's
        # processor.accumulate) and exit cleanly instead of crashing the whole job.
        if "unpack non-iterable NoneType" not in str(e):
            raise
        print("All files in this chunk have 0 events; saving an empty output.")
        output = {"out": {}, "processed": set(), "exception": 0}

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    coffea.util.save(output, args.output)

    print("Saved:", args.output)


if __name__ == "__main__":
    main()