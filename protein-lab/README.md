# Protein Lab

Fold a protein, break it with a single mutation, watch both versions move in water,
then search for a drug that fits. All on one KodeBox GPU server.

No prior biology needed. Every step is one command.

---

## What you need

A KodeBox GPU server:

- Image: **AI on GPU**
- Size: GPU, 16 GB RAM + 1 GPU (NVIDIA Tesla T4, 16 GB)
- Turn **Auto-Delete off** so your results are not removed after seven days

## Install

```bash
git clone https://github.com/kodekloudhub/kodebox-projects.git
cd kodebox-projects/protein-lab
bash setup/install.sh
```

Takes about 15 minutes. Most of it is downloading the AlphaFold2 weights (7.3 GB),
which happens once and survives a server stop.

When it finishes it prints the address of your results page.

## Your first fold

```bash
lab targets          # see the starter proteins
lab fold insulin     # predict its 3D shape on the GPU
lab compare insulin  # line it up against the real structure from the Protein Data Bank
```

Then open the results page it printed.

---

## Commands

| Command | What it does |
|---|---|
| `lab targets` | List the starter proteins and their known mutations |
| `lab fold <target or file.fasta>` | Predict a 3D structure with ColabFold (AlphaFold2) |
| `lab compare <run>` | Line your prediction up against the real solved structure |
| `lab mutate <target> <MUT>` | Change one amino acid and fold it again, e.g. `lab mutate hbb E6V` |
| `lab simulate <run> --ns 10` | Molecular dynamics in water with OpenMM. Runs in the background, resumes after a restart |
| `lab watch <run>` | Live progress of a running simulation |
| `lab analyze <run> [<run2>]` | Charts: how far the shape drifts, which parts wobble most |
| `lab movie <run> [<run2>]` | Animated 3D view of the simulation, side by side |
| `lab dock <run> --library approved-drugs` | Dock a drug library into the pocket with gnina |
| `lab report <run> [<run2>]` | One shareable page with everything |
| `lab view <run>` / `lab url` | Links to a run's 3D view, or to your results page |

## Starter proteins

| Name | Why it's interesting | Mutations |
|---|---|---|
| `insulin` | Small and fast, a good first fold | |
| `gfp` | The jellyfish protein that glows green | |
| `hbb` | Haemoglobin. Carries oxygen in red blood cells | `E6V` sickle cell |
| `p53` | Stops damaged cells dividing. Broken in about half of all cancers | `R175H` |
| `kras` | A cell growth switch | `G12C` lung cancer |
| `spike-rbd` | The part of SARS-CoV-2 that grips human cells | `N501Y` |

You are not limited to these. Any sequence works:

```bash
lab fold my-protein.fasta
```

---

## A worked example: sickle cell

```bash
lab fold hbb
lab mutate hbb E6V
```

One letter out of 146 changes, and the overall shape moves by about 0.1 Å — basically
nothing. The disease isn't caused by the protein folding wrong. Open the 3D view and
you can see what did change: one spot on the surface went from something water likes to
something water doesn't. That sticky patch makes haemoglobin clump into fibres.

```bash
lab simulate hbb --ns 10
lab simulate hbb-E6V --ns 10
lab watch hbb-E6V
lab analyze hbb hbb-E6V
lab movie hbb hbb-E6V
lab report hbb-E6V
```

---

## How to use it

An hour a day is plenty. Simulations keep running after you close the browser and
resume if the server restarts, so start one before you log off and read the results
in the morning.

Drop FASTA files in `~/lab/inbox/` to queue your own proteins.

## Where things live

```
~/lab/runs/<name>/     model.pdb, trajectory, charts, 3D view for each run
~/lab/cache/           downloaded sequences and drug structures
~/lab/index.html       your results page
```

Stopped servers keep all of it.

---

## What's under the hood

- **[ColabFold](https://github.com/sokrypton/ColabFold)** runs AlphaFold2 to predict structures.
  The sequence search uses ColabFold's public MSA server, since the full databases are
  about 2 TB and will not fit on the disk. Results are cached locally.
- **[OpenMM](https://openmm.org/)** runs the molecular dynamics on the GPU.
- **[gnina](https://github.com/gnina/gnina)** does the drug docking.
- Drug structures come from **PubChem** by name, cached after the first lookup.

## Troubleshooting

**`gnina: libcudart.so.12: cannot open shared object file`**
Re-run `bash setup/install.sh`. gnina is built against CUDA 12 and the installer puts
those libraries in their own folder so they don't disturb OpenMM.

**A simulation seems to have stopped**
It hasn't. `lab watch <run>` reattaches. Progress is saved every few minutes, so even a
server restart only costs you the last couple of minutes.

**The results page won't load**
`lab url` prints the current address. KodeBox IPs change when a server stops and starts,
and the page picks up the new one automatically on boot.

---

*For education and research only. Not for clinical or diagnostic use.*
