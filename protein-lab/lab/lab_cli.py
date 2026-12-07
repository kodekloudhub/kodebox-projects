#!/usr/bin/env python3
"""lab: the Protein Lab command for KodeBox.

  lab targets                      list starter proteins
  lab fold <target|file.fasta>     predict a 3D structure with ColabFold
  lab compare <name>               line the prediction up with the real PDB structure
  lab mutate <target> <MUT>        fold a mutant, e.g. lab mutate hbb E6V
  lab simulate <name> [--ns 20]    molecular dynamics with OpenMM (runs in background, resumable)
  lab watch <name>                 live progress of a simulation
  lab analyze <name> [<name2>]     RMSD / RMSF charts (compare two runs side by side)
  lab report <name> [<name2>]      one shareable page with everything
  lab movie <name> [<name2>]       animated 3D view of the simulation
  lab dock <name> [--library L]    dock a drug library into the pocket
  lab view <name>                  link to the 3D view of a run
  lab url                          link to your results page
  lab web                          rebuild the results page
"""
import argparse
import glob
import html
import re
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

LAB_HOME = Path(os.environ.get("LAB_HOME", Path.home() / "lab"))
RUNS = LAB_HOME / "runs"
CACHE = LAB_HOME / "cache"
CODE_DIR = Path(__file__).resolve().parent
TARGETS = json.loads((CODE_DIR / "targets.json").read_text())
COLABFOLD = os.environ.get("COLABFOLD_BATCH", "colabfold_batch")
LAB_PYTHON = os.environ.get("LAB_PYTHON", sys.executable)

# Run names can come from a user's own file names, and the results pages are served
# on a public port, so everything interpolated into HTML or JS is escaped.
_UNSAFE = re.compile(r"[^A-Za-z0-9._-]")


def safe_name(s):
    """A run name that is safe as a folder name, a URL path and page text."""
    out = _UNSAFE.sub("-", str(s)).strip("-.")
    return (out or "run")[:64]


def esc(s):
    """Escape for an HTML text node or a quoted attribute."""
    return html.escape(str(s), quote=True)


def js(s):
    """Escape for a JavaScript string literal."""
    return json.dumps(str(s))


GREEN, CYAN, YELLOW, RED, BOLD, DIM, RESET = (
    "\033[32m", "\033[36m", "\033[33m", "\033[31m", "\033[1m", "\033[2m", "\033[0m")

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def say(msg, colour=""):
    print(f"{colour}{msg}{RESET}", flush=True)


def die(msg):
    say(f"✗ {msg}", RED)
    sys.exit(1)


def run_dir(name):
    d = RUNS / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def meta_path(name):
    return RUNS / name / "run.json"


def load_meta(name):
    p = meta_path(name)
    if not p.exists():
        die(f"No run called '{name}'. Try: lab fold {name}")
    return json.loads(p.read_text())


def save_meta(name, meta):
    meta_path(name).write_text(json.dumps(meta, indent=2))


# ---------------------------------------------------------------- sequences

def uniprot_sequence(acc):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{acc}.fasta"
    if not f.exists():
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        with urllib.request.urlopen(url, timeout=30) as r:
            f.write_bytes(r.read())
    lines = f.read_text().splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">"))


def target_chains(key):
    """Return list of (sequence, number_from) for a starter target."""
    t = TARGETS[key]
    out = []
    for c in t["chains"]:
        seq = uniprot_sequence(c["uniprot"])[c["start"] - 1:c["end"]]
        out.append((seq, c["number_from"]))
    return out


def read_fasta(path):
    seqs, cur = [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        elif line.strip():
            cur.append(line.strip().replace(":", ""))
    if cur:
        seqs.append("".join(cur))
    return seqs


# ---------------------------------------------------------------- fold

def friendly_colabfold_line(line, seen):
    """Turn ColabFold's log into short progress lines (None = hide).
    `seen` is a set used to print one-off stages only once."""
    import re
    s = line.strip()

    def once(key, msg):
        if key in seen:
            return None
        seen.add(key)
        return msg

    if "Running on GPU" in s:
        return once("gpu", f"{GREEN}GPU found{RESET}")
    if s.startswith("SUBMIT") or s.startswith("PENDING") or s.startswith("RUNNING"):
        return once("msa", f"{CYAN}searching sequence databases for related proteins…{RESET}")
    if s.startswith("COMPLETE") and "100%" in s:
        return once("msa_done", f"{CYAN}sequence search done{RESET}")
    if "Setting max_seq" in s:
        return once("predict", f"{CYAN}predicting the 3D structure on the GPU…{RESET}")
    m = re.search(r"(model_\d)\S*\s+recycle=(\d+)\s+pLDDT=([\d.]+)", s)
    if m:
        return f"{m.group(1)}  recycle {m.group(2)}  pLDDT {YELLOW}{m.group(3)}{RESET}"
    m = re.search(r"(model_\d)\S*\s+took\s+([\d.]+)s", s)
    if m:
        return f"{GREEN}{m.group(1)} done in {float(m.group(2)):.0f}s{RESET}"
    if "reranking" in s.lower():
        return once("rank", "ranking models")
    return None


def do_fold(name, chains, extra_meta, full=False):
    d = run_dir(name)
    fasta = d / "input.fasta"
    fasta.write_text(f">{name}\n" + ":".join(s for s, _ in chains) + "\n")
    total = sum(len(s) for s, _ in chains)
    say(f"{BOLD}Folding {name}{RESET}  {DIM}({len(chains)} chain(s), {total} amino acids){RESET}")
    for i, (s, start) in enumerate(chains):
        say(f"  chain {chr(65 + i)}: {s[:60]}{'…' if len(s) > 60 else ''}", DIM)

    out = d / "colabfold"
    if out.exists():
        shutil.rmtree(out)
    cmd = [COLABFOLD, str(fasta), str(out),
           "--num-models", "5" if full else "1",
           "--num-recycle", "3", "--model-type", "auto"]
    t0 = time.time()
    log_lines, seen = [], set()
    env = {**os.environ, "PYTHONUNBUFFERED": "1", "TF_CPP_MIN_LOG_LEVEL": "3"}
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                            bufsize=1, env=env)
    for line in proc.stdout:
        log_lines.append(line)
        msg = friendly_colabfold_line(line, seen)
        if msg:
            say(f"  {DIM}{time.time() - t0:5.0f}s{RESET}  {msg}")
    proc.wait()
    (d / "colabfold.log").write_text("".join(log_lines))
    if proc.returncode != 0:
        print("".join(log_lines[-40:]))
        die("ColabFold failed (full log in colabfold.log)")

    best = sorted(glob.glob(str(out / "*rank_001*.pdb")))
    scores = sorted(glob.glob(str(out / "*scores_rank_001*.json")))
    if not best:
        die("ColabFold finished but no model was written")
    shutil.copy(best[0], d / "model.pdb")
    plddt, ptm = None, None
    if scores:
        s = json.loads(Path(scores[0]).read_text())
        plddt = sum(s["plddt"]) / len(s["plddt"])
        ptm = s.get("ptm")

    meta = {"name": name, "chains": [{"sequence": s, "number_from": n} for s, n in chains],
            "plddt": plddt, "ptm": ptm, "fold_seconds": round(time.time() - t0), **extra_meta}
    save_meta(name, meta)

    say(f"✓ Folded in {meta['fold_seconds']}s", GREEN)
    if plddt is not None:
        verdict = ("very confident" if plddt >= 90 else "confident" if plddt >= 70
                   else "low confidence" if plddt >= 50 else "very low confidence")
        say(f"  average pLDDT {plddt:.1f}  ({verdict})")
    say(f"  model: {d / 'model.pdb'}", DIM)
    write_viewer(name)
    build_web()
    return meta


def cmd_fold(a):
    src = a.target
    if src in TARGETS:
        t = TARGETS[src]
        say(f"{t['title']}  {DIM}— {t['why']}{RESET}")
        do_fold(src, target_chains(src), {"target": src, "title": t["title"]}, a.full)
    elif Path(src).exists():
        name = safe_name(a.name or Path(src).stem)
        do_fold(name, [(s, 1) for s in read_fasta(src)], {"title": name}, a.full)
    else:
        die(f"'{src}' is not a starter target or a FASTA file. See: lab targets")


def cmd_mutate(a):
    key, mut = a.target, a.mutation.upper()
    if key not in TARGETS:
        die(f"Unknown target '{key}'. See: lab targets")
    chains = target_chains(key)
    if len(chains) != 1:
        die("Mutations are supported on single-chain targets")
    seq, start = chains[0]
    wt, pos, new = mut[0], int(mut[1:-1]), mut[-1]
    idx = pos - start
    if not 0 <= idx < len(seq):
        die(f"Position {pos} is outside this protein ({start}–{start + len(seq) - 1})")
    if seq[idx] != wt:
        die(f"Position {pos} is {seq[idx]}, not {wt}")
    mseq = seq[:idx] + new + seq[idx + 1:]
    note = TARGETS[key].get("mutations", {}).get(mut, "")
    say(f"{BOLD}{key.upper()} {mut}{RESET}: position {pos} changes {wt} → {new}")
    if note:
        say(f"  {note}", DIM)
    name = f"{key}-{mut}"
    do_fold(name, [(mseq, start)], {"target": key, "mutation": mut, "parent": key,
                                    "title": f"{TARGETS[key]['title']} {mut}"}, a.full)
    if (RUNS / key / "model.pdb").exists():
        rmsd = align_to_parent(name, key)
        say(f"  shape change vs normal {key}: {rmsd:.2f} Å (Cα RMSD)", YELLOW)
        if rmsd < 0.5:
            say("  The overall shape is the same. The change is local: look at the mutated spot in the viewer.", DIM)
        write_viewer(name)
        build_web()
    else:
        say(f"  tip: run 'lab fold {key}' too, to compare with the normal protein", DIM)


def align_to_parent(name, parent):
    """Superpose a mutant model onto its parent and save both for the viewer."""
    from Bio.PDB import PDBParser, PDBIO
    p = PDBParser(QUIET=True)
    par = p.get_structure("p", RUNS / parent / "model.pdb")
    mut = p.get_structure("m", RUNS / name / "model.pdb")
    sup = superpose(aligned_pairs(ca_atoms(par), ca_atoms(mut)))
    sup.apply(list(mut.get_atoms()))
    io = PDBIO()
    io.set_structure(mut)
    io.save(str(RUNS / name / "model_aligned.pdb"))
    shutil.copy(RUNS / parent / "model.pdb", RUNS / name / "reference.pdb")
    meta = load_meta(name)
    meta.update({"reference": f"normal {parent}", "reference_chains": ["A"],
                 "rmsd_to_reference": round(sup.rms, 2)})
    save_meta(name, meta)
    return sup.rms


# ---------------------------------------------------------------- compare

def ca_atoms(structure, chain_ids=None):
    """Return list of (one-letter, CA atom) in chain order."""
    out = []
    model = next(iter(structure))
    for chain in model:
        if chain_ids and chain.id not in chain_ids:
            continue
        for res in chain:
            if res.id[0] != " " or "CA" not in res:
                continue
            out.append((THREE_TO_ONE.get(res.get_resname(), "X"), res["CA"]))
    return out


def aligned_pairs(a, b):
    from Bio import Align
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    sa = "".join(x for x, _ in a)
    sb = "".join(x for x, _ in b)
    aln = aligner.align(sa, sb)[0]
    pairs = []
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        for i, j in zip(range(s1, e1), range(s2, e2)):
            pairs.append((a[i][1], b[j][1]))
    return pairs


def superpose(pairs):
    from Bio.PDB import Superimposer
    sup = Superimposer()
    sup.set_atoms([p[0] for p in pairs], [p[1] for p in pairs])
    return sup


def superpose_models(ref_pdb, mov_pdb):
    from Bio.PDB import PDBParser
    p = PDBParser(QUIET=True)
    a = ca_atoms(p.get_structure("a", ref_pdb))
    b = ca_atoms(p.get_structure("b", mov_pdb))
    return superpose(aligned_pairs(a, b)).rms


def cmd_compare(a):
    from Bio.PDB import PDBParser, PDBIO
    name = a.name
    meta = load_meta(name)
    key = meta.get("target")
    if not key or "pdb" not in TARGETS[key]:
        die("No reference structure known for this run")
    t = TARGETS[key]
    pdb_id = t["pdb"]
    d = RUNS / name
    ref = CACHE / f"{pdb_id}.pdb"
    if not ref.exists():
        say(f"→ downloading {pdb_id} from the Protein Data Bank…", CYAN)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.pdb", ref)
    parser = PDBParser(QUIET=True)
    ref_s = parser.get_structure("ref", ref)
    pred_s = parser.get_structure("pred", d / "model.pdb")
    pairs = aligned_pairs(ca_atoms(pred_s), ca_atoms(ref_s, t["pdb_chains"]))
    sup = superpose(pairs)
    sup.apply(list(pred_s.get_atoms()))
    io = PDBIO()
    io.set_structure(pred_s)
    io.save(str(d / "model_aligned.pdb"))
    shutil.copy(ref, d / "reference.pdb")
    meta.update({"reference": pdb_id, "rmsd_to_reference": round(sup.rms, 2),
                 "aligned_residues": len(pairs)})
    save_meta(name, meta)
    say(f"{BOLD}Prediction vs real structure ({pdb_id}){RESET}")
    say(f"  matched {len(pairs)} residues")
    colour = GREEN if sup.rms < 2 else YELLOW
    say(f"  Cα RMSD: {sup.rms:.2f} Å", colour)
    if sup.rms < 1.5:
        say("  That's within the width of a single atom of what the lab solved.", GREEN)
    elif sup.rms < 3:
        say("  Same fold, small differences in the loops.", YELLOW)
    write_viewer(name)
    build_web()


# ---------------------------------------------------------------- simulate

def cmd_simulate(a):
    name = a.name
    load_meta(name)
    d = RUNS / name
    log = d / "simulate.log"
    if a.foreground:
        return simulate(name, a.ns)
    if (d / "sim.pid").exists():
        pid = int((d / "sim.pid").read_text())
        if Path(f"/proc/{pid}").exists():
            die(f"A simulation of {name} is already running (pid {pid}). Watch it: lab watch {name}")
    cmd = [LAB_PYTHON, str(Path(__file__).resolve()), "simulate", name, "--ns", str(a.ns), "--foreground"]
    with open(log, "a") as fh:
        p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True)
    (d / "sim.pid").write_text(str(p.pid))
    say(f"✓ Simulation of {name} started in the background ({a.ns} ns)", GREEN)
    say(f"  It keeps running after you log out and resumes if the server restarts.", DIM)
    say(f"  Watch it live:  lab watch {name}")


def simulate(name, ns):
    import openmm as mm
    from openmm import app, unit
    d = RUNS / name
    solvated = d / "solvated.pdb"
    state_xml = d / "state.xml"
    progress_f = d / "progress.json"
    stats_f = d / "stats.csv"
    dt = 0.004 * unit.picoseconds
    chunk = 25_000                       # 100 ps per chunk
    frame_every = 5_000                  # one frame every 20 ps
    total_steps = int(ns * 1000 / 0.004)

    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    if not solvated.exists():
        from pdbfixer import PDBFixer
        print("preparing: fixing structure, adding hydrogens, water and salt", flush=True)
        fixer = PDBFixer(filename=str(d / "model.pdb"))
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        modeller = app.Modeller(fixer.topology, fixer.positions)
        modeller.addSolvent(ff, padding=1.0 * unit.nanometer, ionicStrength=0.15 * unit.molar,
                            boxShape="octahedron")
        with open(solvated, "w") as fh:
            app.PDBFile.writeFile(modeller.topology, modeller.positions, fh)
    pdb = app.PDBFile(str(solvated))
    top = pdb.topology
    protein_idx = [a.index for a in top.atoms() if a.residue.name in THREE_TO_ONE or a.residue.name in ("HID", "HIE", "HIP", "CYX")]
    if not (d / "protein.pdb").exists():
        sub = app.Modeller(top, pdb.positions)
        sub.delete([r for r in top.residues() if r.name in ("HOH", "NA", "CL")])
        with open(d / "protein.pdb", "w") as fh:
            app.PDBFile.writeFile(sub.topology, sub.positions, fh)

    system = ff.createSystem(top, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                             constraints=app.HBonds, hydrogenMass=1.5 * unit.amu)
    system.addForce(mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin))
    integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, dt)
    platform = mm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(top, system, integrator, platform, {"Precision": "mixed"})

    progress = json.loads(progress_f.read_text()) if progress_f.exists() else {}
    resuming = state_xml.exists()
    if resuming:
        sim.loadState(str(state_xml))
        done = progress.get("steps_done", 0)
        print(f"resuming from {done * 0.004 / 1000:.2f} ns", flush=True)
    else:
        sim.context.setPositions(pdb.positions)
        print("minimising energy", flush=True)
        sim.minimizeEnergy()
        sim.context.setVelocitiesToTemperature(300 * unit.kelvin)
        print("warming up (100 ps)", flush=True)
        sim.step(25_000)
        done = 0
        stats_f.write_text("step,time_ns,potential_kj,temperature_k,ns_per_day\n")

    progress.update({"total_steps": total_steps, "atoms": top.getNumAtoms(),
                     "protein_atoms": len(protein_idx), "status": "running",
                     "started": progress.get("started", time.time())})
    progress_f.write_text(json.dumps(progress))

    sim.reporters.append(app.DCDReporter(str(d / "trajectory.dcd"), frame_every,
                                         append=resuming and (d / "trajectory.dcd").exists(),
                                         atomSubset=protein_idx))
    dof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    kB = unit.MOLAR_GAS_CONSTANT_R

    while done < total_steps:
        n = min(chunk, total_steps - done)
        t0 = time.time()
        sim.step(n)
        wall = time.time() - t0
        done += n
        st = sim.context.getState(getEnergy=True)
        temp = (2 * st.getKineticEnergy() / (dof * kB)).value_in_unit(unit.kelvin)
        pe = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        speed = (n * 0.004 / 1000) / wall * 86400
        with open(stats_f, "a") as fh:
            fh.write(f"{done},{done * 0.004 / 1000:.3f},{pe:.1f},{temp:.1f},{speed:.1f}\n")
        sim.saveState(str(state_xml))
        progress.update({"steps_done": done, "ns_per_day": round(speed, 1), "updated": time.time()})
        progress_f.write_text(json.dumps(progress))

    progress["status"] = "finished"
    progress_f.write_text(json.dumps(progress))
    (d / "sim.pid").unlink(missing_ok=True)
    print("finished", flush=True)
    build_web()


def cmd_watch(a):
    d = RUNS / a.name
    pf = d / "progress.json"
    say(f"{BOLD}Simulation: {a.name}{RESET}  {DIM}(Ctrl+C to stop watching; the run keeps going){RESET}")
    try:
        while True:
            if not pf.exists():
                tail = (d / "simulate.log").read_text().strip().splitlines()[-1:] if (d / "simulate.log").exists() else ["starting…"]
                print(f"\r  {tail[0]:<70}", end="", flush=True)
            else:
                p = json.loads(pf.read_text())
                done, total = p.get("steps_done", 0), p["total_steps"]
                frac = done / total
                bar = "█" * int(frac * 30) + "░" * (30 - int(frac * 30))
                last = (d / "stats.csv").read_text().strip().splitlines()[-1].split(",")
                temp = last[3] if last[0] != "step" else "—"
                eta = ""
                if p.get("ns_per_day"):
                    hrs = (total - done) * 0.004 / 1000 / p["ns_per_day"] * 24
                    eta = f"{hrs:.1f} h left"
                print(f"\r  {bar} {done * 0.004 / 1000:6.2f}/{total * 0.004 / 1000:.0f} ns  "
                      f"{p.get('ns_per_day', 0):6.0f} ns/day  {temp} K  {p['atoms']:,} atoms  {eta}   ",
                      end="", flush=True)
                if p.get("status") == "finished":
                    print()
                    say("✓ finished", GREEN)
                    return
            time.sleep(2)
    except KeyboardInterrupt:
        print()


# ---------------------------------------------------------------- analyze

def cmd_analyze(a):
    import mdtraj as md
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    names = a.names
    colours = ["#2563eb", "#dc2626"]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 7))
    for i, name in enumerate(names):
        d = RUNS / name
        if not (d / "trajectory.dcd").exists():
            die(f"No simulation found for {name}")
        traj = md.load(str(d / "trajectory.dcd"), top=str(d / "protein.pdb"))
        ca = traj.topology.select("name CA")
        traj.superpose(traj, 0, atom_indices=ca)
        rmsd = md.rmsd(traj, traj, 0, atom_indices=ca) * 10
        t_ns = [k * 0.02 for k in range(traj.n_frames)]
        rmsf = md.rmsf(traj, traj, 0, atom_indices=ca) * 10
        resnums = [traj.topology.atom(k).residue.resSeq for k in ca]
        meta = load_meta(name)
        offset = meta["chains"][0]["number_from"] - 1 if meta.get("chains") else 0
        resnums = [r + offset for r in resnums]
        ax1.plot(t_ns, rmsd, color=colours[i], label=name, lw=1.2)
        ax2.plot(resnums, rmsf, color=colours[i], label=name, lw=1.2)
        say(f"{BOLD}{name}{RESET}: {traj.n_frames} frames, {t_ns[-1]:.1f} ns")
        say(f"  average drift (RMSD): {rmsd[len(rmsd)//2:].mean():.2f} Å   "
            f"most flexible residue: {resnums[rmsf.argmax()]} ({rmsf.max():.1f} Å)")
        if meta.get("mutation"):
            mpos = int(meta["mutation"][1:-1])
            ax2.axvline(mpos, color="#dc2626", ls="--", lw=0.8)
    ax1.set_xlabel("time (ns)"); ax1.set_ylabel("RMSD (Å)"); ax1.set_title("How far the shape drifts")
    ax2.set_xlabel("residue"); ax2.set_ylabel("RMSF (Å)"); ax2.set_title("Which parts wobble most")
    for ax in (ax1, ax2):
        ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout()
    out = RUNS / names[0] / ("analysis-" + "-vs-".join(names) + ".png")
    fig.savefig(out, dpi=130)
    say(f"✓ chart saved: {out}", GREEN)
    build_web()


# ---------------------------------------------------------------- dock

GNINA = os.environ.get("GNINA", "/opt/protein-lab/bin/gnina")
FPOCKET = os.environ.get("FPOCKET", "fpocket")
LIBRARIES = json.loads((CODE_DIR / "libraries.json").read_text())


def pubchem_smiles(name):
    """Look up one drug's SMILES on PubChem. Cached on disk after the first time."""
    import urllib.parse
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / "smiles.json"
    store = json.loads(f.read_text()) if f.exists() else {}
    if name not in store:
        for prop in ("CanonicalSMILES", "ConnectivitySMILES", "SMILES"):
            url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                   f"{urllib.parse.quote(name)}/property/{prop}/TXT")
            try:
                with urllib.request.urlopen(url, timeout=30) as r:
                    store[name] = r.read().decode().strip().splitlines()[0]
                break
            except Exception:
                continue
        else:
            say(f"  could not look up {name} on PubChem", YELLOW)
            return None
        f.write_text(json.dumps(store, indent=2))
        time.sleep(0.2)
    return store[name]


def build_ligands(names, out_sdf):
    """Fetch each drug and build a 3D shape of it. Returns the ones that worked."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    writer = Chem.SDWriter(str(out_sdf))
    made = []
    for n in names:
        smi = pubchem_smiles(n)
        if not smi:
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None:
            say(f"  skipped {n} (could not read its structure)", YELLOW)
            continue
        m = Chem.AddHs(m)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(m, params) != 0:
            say(f"  skipped {n} (could not build a 3D shape)", YELLOW)
            continue
        try:
            AllChem.MMFFOptimizeMolecule(m, maxIters=500)
        except Exception:
            pass
        m.SetProp("_Name", n)
        writer.write(m)
        made.append(n)
    writer.close()
    return made


def residue_center(name, number):
    """Centre of one residue, using the user-facing numbering."""
    import numpy as np
    from Bio.PDB import PDBParser
    meta = load_meta(name)
    offset = meta["chains"][0]["number_from"] - 1
    want = number - offset
    s = PDBParser(QUIET=True).get_structure("x", RUNS / name / "model.pdb")
    for chain in next(iter(s)):
        for res in chain:
            if res.id[1] == want:
                return np.mean([a.coord for a in res], axis=0)
    die(f"Residue {number} is not in this model")


def pocket_center(name):
    """Largest pocket found by fpocket."""
    import numpy as np
    from Bio.PDB import PDBParser
    d = RUNS / name
    work = d / "pocket"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir()
    shutil.copy(d / "model.pdb", work / "model.pdb")
    r = subprocess.run([FPOCKET, "-f", str(work / "model.pdb")],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    top = work / "model_out" / "pockets" / "pocket1_atm.pdb"
    if r.returncode != 0 or not top.exists():
        die("Could not find a pocket. Give one with --residue <number>.")
    s = PDBParser(QUIET=True).get_structure("p", top)
    return np.mean([a.coord for a in s.get_atoms()], axis=0)


def cmd_dock(a):
    name = a.name
    meta = load_meta(name)
    d = RUNS / name

    if not shutil.which(GNINA) and not Path(GNINA).exists():
        die("gnina is not installed. Re-run: bash setup/install.sh")

    names = LIBRARIES.get(a.library)
    if names is None:
        die(f"Unknown library '{a.library}'. Choose from: "
            + ", ".join(k for k in LIBRARIES if not k.startswith('_')))

    if a.residue:
        center, where = residue_center(name, a.residue), f"residue {a.residue}"
    elif meta.get("mutation"):
        n = int(meta["mutation"][1:-1])
        center, where = residue_center(name, n), f"the {meta['mutation']} mutation site"
    else:
        say("→ looking for the biggest pocket on the surface…", CYAN)
        center, where = pocket_center(name), "the biggest pocket"

    say(f"{BOLD}Docking into {meta.get('title', name)}{RESET}")
    say(f"  target site: {where}  ({center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f})", DIM)

    lig = d / f"ligands-{a.library}.sdf"
    say(f"→ fetching {len(names)} molecules from PubChem and building 3D shapes…", CYAN)
    made = build_ligands(names, lig)
    say(f"  ready: {len(made)} molecules")

    rec = d / "protein.pdb" if (d / "protein.pdb").exists() else d / "model.pdb"
    out = d / f"docked-{a.library}.sdf"
    cmd = [GNINA, "-r", str(rec), "-l", str(lig),
           "--center_x", f"{center[0]:.2f}", "--center_y", f"{center[1]:.2f}",
           "--center_z", f"{center[2]:.2f}",
           "--size_x", str(a.box), "--size_y", str(a.box), "--size_z", str(a.box),
           "-o", str(out), "--exhaustiveness", str(a.exhaustiveness),
           "--num_modes", "1", "--seed", "42"]
    say(f"→ docking all {len(made)} molecules on the GPU…", CYAN)
    t0 = time.time()
    # gnina prints a progress bar per ligand, then a results table. Count the
    # tables so we can show real progress instead of a silent wait.
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    lines, done = [], 0
    for line in proc.stdout:
        lines.append(line)
        if "affinity" in line.lower() and "mode" in line.lower():
            done += 1
            name_i = made[done - 1] if done <= len(made) else ""
            bar = "\u2588" * int(done / len(made) * 24)
            say(f"  {DIM}{time.time() - t0:5.0f}s{RESET}  {bar:<24} "
                f"{done}/{len(made)}  {DIM}{name_i}{RESET}")
    proc.wait()
    (d / "gnina.log").write_text("".join(lines))
    if proc.returncode != 0 or not out.exists():
        print("".join(lines[-30:]))
        die("gnina failed (full log in gnina.log)")

    results = read_docking(out)
    if not results:
        die("gnina finished but produced no scores")
    results.sort(key=lambda r: -r["cnn_affinity"])
    meta["docking"] = {"library": a.library, "site": where, "results": results}
    save_meta(name, meta)

    say("")
    say(f"{BOLD}Best fits{RESET}  {DIM}(higher score = fits the pocket better){RESET}")
    say(f"  {'#':>2}  {'molecule':<16}{'score':>7}  {'energy':>9}")
    for i, r in enumerate(results[:10], 1):
        mark = GREEN if i <= 3 else ""
        say(f"  {i:>2}  {mark}{r['name']:<16}{r['cnn_affinity']:>7.2f}  "
            f"{r['affinity']:>6.1f} kcal{RESET}")
    say(f"  {DIM}…{len(results) - 10} more in the results page{RESET}" if len(results) > 10 else "")
    say(f"✓ Docked {len(results)} molecules in {time.time() - t0:.0f}s", GREEN)
    write_docking_page(name)
    build_web()


def read_docking(sdf):
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    best = {}
    for m in Chem.SDMolSupplier(str(sdf), sanitize=False):
        if m is None:
            continue
        n = m.GetProp("_Name") if m.HasProp("_Name") else "?"
        try:
            cnn = float(m.GetProp("CNNaffinity"))
            aff = float(m.GetProp("minimizedAffinity"))
        except KeyError:
            continue
        if n not in best or cnn > best[n]["cnn_affinity"]:
            best[n] = {"name": n, "cnn_affinity": cnn, "affinity": aff}
    return list(best.values())


# ---------------------------------------------------------------- movie

MOVIE_PAGE = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="cache-control" content="no-cache"><title>{title}</title>
<script src="{lib}"></script>
<style>body{{margin:0;font-family:system-ui,sans-serif;background:#0b0f17;color:#e5e7eb}}
header{{padding:14px 18px}}h1{{font-size:18px;margin:0}}p{{margin:4px 0;color:#9ca3af;font-size:14px}}
.wrap{{display:flex;flex-wrap:wrap;gap:12px;padding:0 18px 18px}}
.pane{{flex:1 1 380px;min-width:280px}}
.pane h2{{font-size:14px;margin:0 0 6px;font-weight:600}}
.box{{height:62vh;min-height:320px;position:relative;border:1px solid #1f2937;border-radius:10px;overflow:hidden}}
button{{background:#1f2937;color:#e5e7eb;border:1px solid #374151;border-radius:6px;padding:5px 12px;font-size:13px;cursor:pointer}}
button:hover{{border-color:#3b82f6}}
a{{color:#60a5fa}}</style></head><body>
<header><h1>{title}</h1><p>{subtitle} &middot; <button onclick="toggle()">pause</button> &middot; <a href="{home}">all results</a></p></header>
<div class="wrap">{panes}</div>
<script>
const viewers=[];let running=true;
function pageScroll(id){{var el=document.getElementById(id);if(!el)return;
 el.addEventListener('wheel',function(e){{e.stopImmediatePropagation();}},true);}}
function load(id,file,colour,mut){{
  const v=$3Dmol.createViewer(id,{{backgroundColor:'#0b0f17'}});
  viewers.push(v);
  fetch(file).then(r=>r.text()).then(t=>{{
    v.addModelsAsFrames(t,'pdb');
    v.setStyle({{}},{{cartoon:{{color:colour}}}});
    if(mut) v.setStyle({{resi:mut}},{{cartoon:{{color:'#fbbf24'}},stick:{{colorscheme:'yellowCarbon',radius:0.35}}}});
    v.zoomTo();v.render();v.animate({{loop:'forward',reps:0,interval:60}});pageScroll(id);
  }});
}}
function toggle(){{running=!running;viewers.forEach(v=>running?v.animate({{loop:'forward',reps:0,interval:60}}):v.pauseAnimate());
  document.querySelector('button').textContent=running?'pause':'play';}}
{loads}
</script></body></html>"""


def cmd_movie(a):
    import mdtraj as md
    names = a.names
    panes, loads = [], []
    for i, name in enumerate(names):
        d = RUNS / name
        if not (d / "trajectory.dcd").exists():
            die(f"No simulation found for {name}. Run: lab simulate {name}")
        meta = load_meta(name)
        say(f"{BOLD}{name}{RESET}: reading the simulation…")
        traj = md.load(str(d / "trajectory.dcd"), top=str(d / "protein.pdb"))
        ca = traj.topology.select("name CA")
        traj.superpose(traj, 0, atom_indices=ca)
        step = max(1, traj.n_frames // a.frames)
        clip = traj[::step][:a.frames]
        out = d / "movie.pdb"
        clip.save_pdb(str(out))
        say(f"  {clip.n_frames} frames from {traj.n_frames} "
            f"({traj.n_frames * 0.02:.1f} ns) → {out.name}", DIM)

        mut = ""
        if meta.get("mutation"):
            resi = int(meta["mutation"][1:-1]) - meta["chains"][0]["number_from"] + 1
            mut = str(resi)
        colour = "#dc2626" if meta.get("mutation") else "#2563eb"
        label = meta.get("title", name) + (f"  ({meta['mutation']})" if meta.get("mutation") else "  (normal)")
        panes.append(f'<div class="pane"><h2>{esc(label)}</h2>'
                     f'<div class="box" id="v{i}"></div></div>')
        loads.append(f"load('v{i}',{js(name + '/movie.pdb')},{js(colour)},{mut or 'null'});")

    # the page lives one level above the runs so it can show two of them
    page = RUNS / f"movie-{safe_name('-vs-'.join(names))}.html"
    title = esc("How it moves: " + " vs ".join(names))
    sub = esc(f"{a.frames} frames of a real simulation, on repeat")
    page.write_text(MOVIE_PAGE.format(title=title, subtitle=sub,
                                      lib="../assets/3Dmol-min.js", home="../index.html",
                                      panes="".join(panes), loads="\n".join(loads)))
    base = (LAB_HOME / "url.txt").read_text().strip() if (LAB_HOME / "url.txt").exists() else ""
    meta = load_meta(names[0])
    meta["movie"] = page.name
    save_meta(names[0], meta)
    build_web()
    say(f"✓ Movie: {base}/runs/{page.name}", GREEN)


# ---------------------------------------------------------------- web

VIEWER = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="cache-control" content="no-cache"><title>{title}</title>
<script src="../../assets/3Dmol-min.js"></script>
<style>body{{margin:0;font-family:system-ui,sans-serif;background:#0b0f17;color:#e5e7eb}}
header{{padding:14px 18px}}h1{{font-size:18px;margin:0}}p{{margin:4px 0;color:#9ca3af;font-size:14px}}
#v{{width:100%;height:calc(100vh - 110px);position:relative}}
.k span{{display:inline-block;padding:2px 8px;margin-right:4px;border-radius:4px;font-size:12px;color:#000}}
a{{color:#60a5fa}}</style></head><body>
<header><h1>{title}</h1><p>{subtitle}</p>
<p class="k"><span style="background:#0053d6;color:#fff">very confident</span><span style="background:#65cbf3">confident</span><span style="background:#ffdb13">low</span><span style="background:#ff7d45">very low</span> {extra} · <a href="../../index.html">all results</a></p></header>
<div id="v"></div><script>
const v=$3Dmol.createViewer('v',{{backgroundColor:'#0b0f17'}});
fetch('{model}').then(r=>r.text()).then(t=>{{
 const m=v.addModel(t,'pdb');
 m.setStyle({{}},{{cartoon:{{colorfunc:a=>a.b>=90?'#0053d6':a.b>=70?'#65cbf3':a.b>=50?'#ffdb13':'#ff7d45'}}}});
 {ref}
 v.zoomTo();v.spin('y',0.6);v.render();}});
</script></body></html>"""

REF_JS = """fetch('reference.pdb').then(r=>r.text()).then(t=>{const r=v.addModel(t,'pdb');
 r.setStyle({},{});r.setStyle({chain:%s,hetflag:false},{cartoon:{color:'#e5e7eb',opacity:0.6}});v.render();});"""

MUT_JS = """
 m.setStyle({resi:%(resi)d},{cartoon:{color:'#ef4444'},stick:{colorscheme:'redCarbon',radius:0.3}});
 v.addLabel('%(label)s',{fontSize:16,fontColor:'#fff',backgroundColor:'#ef4444',backgroundOpacity:0.9},{resi:%(resi)d,atom:'CA'});"""


def write_viewer(name):
    d = RUNS / name
    meta = json.loads(meta_path(name).read_text())
    sub = f"average pLDDT {meta['plddt']:.1f}" if meta.get("plddt") else ""
    model, ref, extra = "model.pdb", "", ""
    if meta.get("reference") and (d / "model_aligned.pdb").exists():
        key = meta["target"]
        model = "model_aligned.pdb"
        chains = meta.get("reference_chains") or TARGETS[key]["pdb_chains"]
        ref = REF_JS % json.dumps(chains)
        what = meta["reference"] if meta.get("mutation") else f"the real structure ({meta['reference']})"
        sub += f" · {meta['rmsd_to_reference']} Å from {what}, shown in grey"
    if meta.get("mutation"):
        mut = meta["mutation"]
        resi = int(mut[1:-1]) - meta["chains"][0]["number_from"] + 1
        ref += MUT_JS % {"resi": resi, "label": mut}
        extra = f'<span style="background:#ef4444;color:#fff">{mut}</span>'
    (d / "view.html").write_text(VIEWER.format(title=esc(meta.get("title", name)),
                                               subtitle=esc(sub), model=esc(model),
                                               ref=ref, extra=extra))


DOCK_PAGE = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="cache-control" content="no-cache"><title>{title} - docking</title>
<script src="../../assets/3Dmol-min.js"></script>
<style>body{{margin:0;font-family:system-ui,sans-serif;background:#0b0f17;color:#e5e7eb}}
header{{padding:14px 18px}}h1{{font-size:18px;margin:0}}p{{margin:4px 0;color:#9ca3af;font-size:14px}}
.wrap{{display:flex;flex-wrap:wrap;gap:16px;padding:0 18px 18px}}
#v{{flex:1 1 420px;height:70vh;min-width:300px;position:relative;border-radius:10px;overflow:hidden}}
table{{flex:1 1 360px;border-collapse:collapse;font-size:14px;height:fit-content}}
th,td{{padding:6px 10px;text-align:left;border-bottom:1px solid #1f2937}}
th{{color:#9ca3af;font-weight:500}}
tr.top td{{color:#4ade80;font-weight:600}}
td.n{{text-align:right;font-variant-numeric:tabular-nums}}
a{{color:#60a5fa}}</style></head><body>
<header><h1>{title}</h1>
<p>{count} molecules docked into {site} &middot; higher score = fits better &middot; <a href="view.html">3D model</a> &middot; <a href="../../index.html">all results</a></p></header>
<div class="wrap"><div id="v"></div>
<table><tr><th>#</th><th>molecule</th><th>score</th><th>energy</th></tr>{rows}</table></div>
<script>
const v=$3Dmol.createViewer('v',{{backgroundColor:'#0b0f17'}});
Promise.all([fetch('{receptor}').then(r=>r.text()),fetch('{docked}').then(r=>r.text())])
 .then(([rec,lig])=>{{
  const p=v.addModel(rec,'pdb');
  p.setStyle({{}},{{cartoon:{{color:'#334155',opacity:0.75}}}});
  const l=v.addModel(lig,'sdf');
  l.setStyle({{}},{{stick:{{colorscheme:'greenCarbon',radius:0.18}}}});
  v.zoomTo({{model:l}});v.zoom(0.55);v.spin('y',0.5);v.render();
  document.getElementById('v').addEventListener('wheel',function(e){{e.stopImmediatePropagation();}},true);}});
</script></body></html>"""


def write_docking_page(name):
    d = RUNS / name
    meta = load_meta(name)
    dock = meta["docking"]
    rows = []
    for i, r in enumerate(dock["results"], 1):
        cls = ' class="top"' if i <= 3 else ""
        rows.append(f'<tr{cls}><td class="n">{i}</td><td>{esc(r["name"])}</td>'
                    f'<td class="n">{r["cnn_affinity"]:.2f}</td>'
                    f'<td class="n">{r["affinity"]:.1f}</td></tr>')
    rec = "protein.pdb" if (d / "protein.pdb").exists() else "model.pdb"
    (d / "docking.html").write_text(DOCK_PAGE.format(
        title=esc(meta.get("title", name)), count=len(dock["results"]),
        site=esc(dock["site"]), rows="".join(rows), receptor=esc(rec),
        docked=esc(f"docked-{safe_name(dock['library'])}.sdf")))


def build_web():
    RUNS.mkdir(parents=True, exist_ok=True)
    cards = []
    for d in sorted(RUNS.iterdir(), key=lambda p: p.stat().st_mtime, reverse=True):
        mp = d / "run.json"
        if not mp.exists():
            continue
        m = json.loads(mp.read_text())
        bits = []
        if m.get("plddt"):
            bits.append(f"pLDDT {m['plddt']:.0f}")
        if m.get("rmsd_to_reference") is not None:
            bits.append(f"{m['rmsd_to_reference']} Å vs {m['reference']}")
        pf = d / "progress.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            bits.append(f"simulation {p.get('steps_done', 0) * 0.004 / 1000:.1f}/"
                        f"{p['total_steps'] * 0.004 / 1000:.0f} ns ({p.get('status')})")
        if m.get("docking"):
            best = m["docking"]["results"][0]["name"]
            bits.append(f"docking: {best} wins")
        imgs = "".join(f'<img src="runs/{esc(d.name)}/{esc(Path(x).name)}" alt="">'
                       for x in sorted(glob.glob(str(d / "analysis-*.png"))))
        cards.append(f'<a class="c" href="runs/{esc(d.name)}/view.html">'
                     f'<h2>{esc(m.get("title", d.name))}</h2>'
                     f'<p>{esc(" · ".join(bits))}</p>{imgs}</a>')
    html = f"""<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="cache-control" content="no-cache">
<title>Protein Lab</title><meta http-equiv="refresh" content="30">
<style>body{{margin:0;padding:20px;font-family:system-ui,sans-serif;background:#0b0f17;color:#e5e7eb}}
h1{{margin:0 0 4px}}.s{{color:#9ca3af;margin:0 0 20px}}.g{{display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:14px}}
.c{{display:block;background:#111827;border:1px solid #1f2937;border-radius:10px;padding:14px;color:inherit;text-decoration:none}}
.c:hover{{border-color:#3b82f6}}.c h2{{font-size:16px;margin:0 0 6px}}.c p{{color:#9ca3af;font-size:13px;margin:0}}
.c img{{width:100%;margin-top:10px;border-radius:6px;background:#fff}}</style></head><body>
<h1>🧬 Protein Lab</h1><p class="s">Running on your KodeBox GPU · {len(cards)} runs</p>
<div class="g">{''.join(cards) or '<p>No runs yet. Try: lab fold insulin</p>'}</div></body></html>"""
    (LAB_HOME / "index.html").write_text(html)


# ---------------------------------------------------------------- report

REPORT = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="cache-control" content="no-cache"><title>{title}</title>
<script src="assets/3Dmol-min.js"></script>
<style>
:root{{--bg:#0b0f17;--card:#111827;--line:#1f2937;--fg:#e5e7eb;--dim:#9ca3af;--accent:#60a5fa}}
*{{box-sizing:border-box}}
body{{margin:0;background:var(--bg);color:var(--fg);font-family:system-ui,-apple-system,sans-serif;line-height:1.6}}
.page{{max-width:900px;margin:0 auto;padding:40px 16px 80px}}
h1{{font-size:30px;margin:0 0 6px;line-height:1.25}}
.lede{{color:var(--dim);margin:0 0 28px;font-size:16px}}
h2{{font-size:19px;margin:36px 0 10px}}
p{{margin:0 0 12px}}
.card{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:16px;margin:14px 0}}
.viewer{{height:60vh;min-height:340px;border-radius:10px;overflow:hidden;position:relative;background:#070a11}}
.stats{{display:flex;flex-wrap:wrap;gap:10px;margin:14px 0}}
.stat{{flex:1 1 150px;background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}}
.stat b{{display:block;font-size:22px;font-weight:650}}
.stat span{{color:var(--dim);font-size:13px}}
img{{width:100%;border-radius:10px;background:#fff}}
table{{width:100%;border-collapse:collapse;font-size:14px}}
th,td{{padding:7px 10px;text-align:left;border-bottom:1px solid var(--line)}}
th{{color:var(--dim);font-weight:500}}
tr.top td{{color:#4ade80;font-weight:600}}
td.n{{text-align:right;font-variant-numeric:tabular-nums}}
a{{color:var(--accent)}}
footer{{margin-top:48px;padding-top:18px;border-top:1px solid var(--line);color:var(--dim);font-size:13px}}
@media(prefers-color-scheme:light){{:root:not([data-theme="dark"]){{--bg:#fff;--card:#f8fafc;--line:#e2e8f0;--fg:#0f172a;--dim:#64748b}}}}
</style></head><body><div class="page">
<h1>{title}</h1>
<p class="lede">{lede}</p>
{stats}
{sections}
<footer>Made on a KodeBox GPU server (NVIDIA Tesla T4) with ColabFold, OpenMM and gnina.<br>
For education and research only. Not for clinical or diagnostic use.</footer>
</div>
<script>
function pageScroll(id){{var el=document.getElementById(id);if(!el)return;
 el.addEventListener('wheel',function(e){{e.stopImmediatePropagation();}},true);}}
function view(id,file,ref,mut){{
 const v=$3Dmol.createViewer(id,{{backgroundColor:'#070a11'}});
 fetch(file).then(r=>r.text()).then(t=>{{
  const m=v.addModel(t,'pdb');
  m.setStyle({{}},{{cartoon:{{color:'#2563eb'}}}});
  if(mut)m.setStyle({{resi:mut}},{{cartoon:{{color:'#ef4444'}},stick:{{colorscheme:'redCarbon',radius:0.3}}}});
  if(ref)fetch(ref).then(r=>r.text()).then(x=>{{const r2=v.addModel(x,'pdb');
    r2.setStyle({{}},{{cartoon:{{color:'#94a3b8',opacity:0.5}}}});v.render();}});
  v.zoomTo();v.spin('y',0.5);v.render();}});
 pageScroll(id);
}}
{calls}
</script></body></html>"""


def _stat(value, label):
    return f'<div class="stat"><b>{value}</b><span>{label}</span></div>'


def cmd_report(a):
    names = a.names
    main = load_meta(names[0])
    d0 = RUNS / names[0]
    stats, sections, calls = [], [], []

    title = main.get("title", names[0])
    if main.get("mutation"):
        title = f"{TARGETS[main['parent']]['title']}: what {main['mutation']} does"
    lede = ("One amino acid changed. Here is what the structure, the movement and the "
            "drug search say about it.") if main.get("mutation") else            "Predicted structure, movement over time, and which molecules fit."

    if main.get("plddt"):
        stats.append(_stat(f"{main['plddt']:.0f}", "confidence (pLDDT)"))
    if main.get("fold_seconds"):
        stats.append(_stat(f"{main['fold_seconds']}s", "to predict on one GPU"))
    if main.get("rmsd_to_reference") is not None:
        stats.append(_stat(f"{main['rmsd_to_reference']} \u00c5", f"from {main['reference']}"))
    pf = d0 / "progress.json"
    if pf.exists():
        pr = json.loads(pf.read_text())
        stats.append(_stat(f"{pr['steps_done'] * 0.004 / 1000:.0f} ns",
                           f"simulated, {pr['atoms']:,} atoms"))

    # structure
    ref = "reference.pdb" if (d0 / "reference.pdb").exists() else ""
    model = "model_aligned.pdb" if (d0 / "model_aligned.pdb").exists() else "model.pdb"
    mut = ""
    if main.get("mutation"):
        mut = str(int(main["mutation"][1:-1]) - main["chains"][0]["number_from"] + 1)
    note = (f"The changed spot is marked in red. Grey is {main['reference']}."
            if ref else "Coloured by how confident the prediction is.")
    sections.append(f'<h2>The structure</h2><p>{esc(note)}</p>'
                    f'<div class="card"><div class="viewer" id="s0"></div></div>')
    calls.append(f"view('s0',{js(f'runs/{names[0]}/{model}')},"
                 f"{js('runs/' + names[0] + '/' + ref) if ref else 'null'},{mut or 'null'});")

    # movement
    charts = sorted(glob.glob(str(d0 / "analysis-*.png")))
    if charts:
        sections.append('<h2>How it moves</h2>'
                        '<p>Both versions were simulated in water at body temperature. '
                        'The top chart shows how far each one drifts from its starting shape. '
                        'The bottom chart shows which parts wobble most.</p>'
                        f'<div class="card"><img src="runs/{esc(names[0])}/'
                        f'{esc(Path(charts[-1]).name)}" alt="simulation charts"></div>')
    if main.get("movie"):
        sections.append(f'<p><a href="runs/{esc(main["movie"])}">'
                        f'Watch them move side by side &rarr;</a></p>')

    # docking
    for n in names:
        m = load_meta(n)
        if not m.get("docking"):
            continue
        rows = []
        for i, r in enumerate(m["docking"]["results"][:12], 1):
            cls = ' class="top"' if i <= 3 else ""
            rows.append(f'<tr{cls}><td class="n">{i}</td><td>{esc(r["name"])}</td>'
                        f'<td class="n">{r["cnn_affinity"]:.2f}</td>'
                        f'<td class="n">{r["affinity"]:.1f}</td></tr>')
        sections.append(
            f'<h2>Which molecules fit</h2>'
            f'<p>{len(m["docking"]["results"])} molecules were docked into '
            f'{esc(m["docking"]["site"])} on the GPU. A higher score means a better fit.</p>'
            f'<div class="card"><table><tr><th>#</th><th>molecule</th><th>score</th>'
            f'<th>energy</th></tr>{"".join(rows)}</table></div>'
            f'<p><a href="runs/{esc(n)}/docking.html">'
            f'See the best fit inside the pocket &rarr;</a></p>')
        break

    out = LAB_HOME / f"report-{safe_name(names[0])}.html"
    out.write_text(REPORT.format(title=esc(title), lede=esc(lede),
                                 stats=f'<div class="stats">{"".join(stats)}</div>' if stats else "",
                                 sections="".join(sections), calls="\n".join(calls)))
    base = (LAB_HOME / "url.txt").read_text().strip() if (LAB_HOME / "url.txt").exists() else ""
    main["report"] = out.name
    save_meta(names[0], main)
    build_web()
    say(f"✓ Report: {base}/{out.name}", GREEN)
    say("  Send that link to anyone. It works on a phone too.", DIM)


# ---------------------------------------------------------------- main

def cmd_view(a):
    meta = load_meta(a.name)
    if meta.get("mutation") and (RUNS / meta["parent"] / "model.pdb").exists():
        align_to_parent(a.name, meta["parent"])
    write_viewer(a.name)
    build_web()
    base = (LAB_HOME / "url.txt").read_text().strip() if (LAB_HOME / "url.txt").exists() else ""
    say(f"✓ 3D view: {base}/runs/{a.name}/view.html", GREEN)


def cmd_targets(_):
    say(f"{BOLD}Starter proteins{RESET}")
    for k, t in TARGETS.items():
        muts = ", ".join(t.get("mutations", {}))
        say(f"  {CYAN}{k:<10}{RESET} {t['title']}")
        say(f"  {'':<10} {DIM}{t['why']}{RESET}")
        if muts:
            say(f"  {'':<10} {YELLOW}mutations: {muts}{RESET}")


def main():
    ap = argparse.ArgumentParser(prog="lab", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("targets").set_defaults(fn=cmd_targets)
    p = sp.add_parser("fold"); p.add_argument("target"); p.add_argument("--name"); p.add_argument("--full", action="store_true"); p.set_defaults(fn=cmd_fold)
    p = sp.add_parser("compare"); p.add_argument("name"); p.set_defaults(fn=cmd_compare)
    p = sp.add_parser("mutate"); p.add_argument("target"); p.add_argument("mutation"); p.add_argument("--full", action="store_true"); p.set_defaults(fn=cmd_mutate)
    p = sp.add_parser("simulate"); p.add_argument("name"); p.add_argument("--ns", type=float, default=20); p.add_argument("--foreground", action="store_true"); p.set_defaults(fn=cmd_simulate)
    p = sp.add_parser("watch"); p.add_argument("name"); p.set_defaults(fn=cmd_watch)
    p = sp.add_parser("analyze"); p.add_argument("names", nargs="+"); p.set_defaults(fn=cmd_analyze)
    p = sp.add_parser("report"); p.add_argument("names", nargs="+"); p.set_defaults(fn=cmd_report)
    p = sp.add_parser("movie"); p.add_argument("names", nargs="+")
    p.add_argument("--frames", type=int, default=60); p.set_defaults(fn=cmd_movie)
    p = sp.add_parser("dock"); p.add_argument("name")
    p.add_argument("--library", default="approved-drugs")
    p.add_argument("--residue", type=int)
    p.add_argument("--box", type=int, default=24)
    p.add_argument("--exhaustiveness", type=int, default=8)
    p.set_defaults(fn=cmd_dock)
    p = sp.add_parser("view"); p.add_argument("name"); p.set_defaults(fn=cmd_view)
    sp.add_parser("url").set_defaults(fn=lambda _: say(
        (LAB_HOME / "url.txt").read_text().strip() if (LAB_HOME / "url.txt").exists() else "results page not set up", GREEN))
    sp.add_parser("web").set_defaults(fn=lambda _: (build_web(), say(f"✓ {LAB_HOME / 'index.html'}", GREEN)))
    a = ap.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    a.fn(a)


if __name__ == "__main__":
    main()
