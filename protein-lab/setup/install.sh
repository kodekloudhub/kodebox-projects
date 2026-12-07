#!/usr/bin/env bash
# Protein Lab installer for a KodeBox "AI on GPU" server.
# Run as the normal user from the protein-lab folder:  bash setup/install.sh
set -euo pipefail

SRC="$(cd "$(dirname "$0")/.." && pwd)"
OPT=/opt/protein-lab
LAB_HOME="$HOME/lab"
MAMBA_ROOT="$OPT/mamba"
step() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }

step "Checking the GPU"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader

step "Installing system packages"
sudo DEBIAN_FRONTEND=noninteractive apt-get update -qq
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq bzip2 git wget curl build-essential >/dev/null
echo "ok"

sudo mkdir -p "$OPT" && sudo chown "$USER" "$OPT"
mkdir -p "$LAB_HOME"/{runs,cache,inbox,assets}

step "Installing micromamba"
if [ ! -x "$OPT/bin/micromamba" ]; then
  mkdir -p "$OPT/bin"
  curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$OPT" bin/micromamba
fi
MM="$OPT/bin/micromamba"
export MAMBA_ROOT_PREFIX="$MAMBA_ROOT"

step "Creating the lab environment (OpenMM, PDBFixer, MDTraj, RDKit, Biopython)"
if [ ! -d "$MAMBA_ROOT/envs/lab" ]; then
  "$MM" create -y -n lab -c conda-forge \
    python=3.11 "openmm>=8.1" pdbfixer mdtraj rdkit biopython openbabel \
    pymol-open-source matplotlib pandas numpy "cuda-version=12"
fi
LAB_PY="$MAMBA_ROOT/envs/lab/bin/python"
"$LAB_PY" -m openmm.testInstallation | tail -n 8

step "Installing ColabFold (AlphaFold2 on your GPU)"
if [ ! -d "$OPT/localcolabfold" ]; then
  cd "$OPT"
  curl -fsSLO https://raw.githubusercontent.com/YoshitakaMo/localcolabfold/main/install_colabbatch_linux.sh
  bash install_colabbatch_linux.sh
  cd - >/dev/null
fi
CF_BIN="$(find "$OPT/localcolabfold" -type f -name colabfold_batch -path '*bin*' | head -n1)"
[ -n "$CF_BIN" ] || { echo "colabfold_batch not found"; exit 1; }
echo "colabfold_batch: $CF_BIN"

step "Installing gnina (drug docking on the GPU) and fpocket"
mkdir -p "$OPT/bin"
# gnina 1.3 is built against CUDA 12, which this server does not ship. Keep those
# libraries in their own folder so they cannot disturb OpenMM's CUDA.
if [ ! -d "$OPT/cuda12" ]; then
  "$MM" create -y -p "$OPT/cuda12" -c conda-forge "cuda-version=12.6" \
    cuda-cudart libcusparse libcufft cuda-nvtx libcublas libcusolver >/dev/null
fi
if [ ! -f "$OPT/bin/gnina.bin" ]; then
  curl -fsSL -o "$OPT/bin/gnina.bin" https://github.com/gnina/gnina/releases/download/v1.3/gnina
  chmod +x "$OPT/bin/gnina.bin"
fi
cat > "$OPT/bin/gnina" <<EOF
#!/usr/bin/env bash
export LD_LIBRARY_PATH="$OPT/cuda12/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
exec "$OPT/bin/gnina.bin" "\$@"
EOF
chmod +x "$OPT/bin/gnina"
"$MM" install -y -n lab -c conda-forge fpocket >/dev/null 2>&1 || echo "fpocket not installed (only needed without --residue)"
"$OPT/bin/gnina" --version 2>&1 | head -n 2 || echo "gnina did not run; docking will be unavailable"

step "Installing the lab command"
rm -rf "$OPT/lab" && cp -r "$SRC/lab" "$OPT/lab"
curl -fsSL -o "$LAB_HOME/assets/3Dmol-min.js" https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js
sudo tee /usr/local/bin/lab >/dev/null <<EOF
#!/usr/bin/env bash
export LAB_HOME="$LAB_HOME"
export COLABFOLD_BATCH="$CF_BIN"
export GNINA="$OPT/bin/gnina"
export FPOCKET="$MAMBA_ROOT/envs/lab/bin/fpocket"
export LAB_PYTHON="$LAB_PY"
exec "$LAB_PY" "$OPT/lab/lab_cli.py" "\$@"
EOF
sudo chmod +x /usr/local/bin/lab
lab web

step "Starting the results page (HTTPS)"
if [ ! -x /usr/local/bin/caddy ]; then
  sudo curl -fsSL -o /usr/local/bin/caddy "https://caddyserver.com/api/download?os=linux&arch=amd64"
  sudo chmod +x /usr/local/bin/caddy
fi
chmod +x "$OPT/lab/web-config.sh"
chmod o+x "$HOME"
sudo tee /etc/systemd/system/protein-lab-web.service >/dev/null <<EOF
[Unit]
Description=Protein Lab results page
After=network-online.target
Wants=network-online.target
[Service]
Environment=LAB_HOME=$LAB_HOME
Environment=HOME=/root
ExecStartPre=$OPT/lab/web-config.sh
ExecStart=/usr/local/bin/caddy run --config /etc/caddy/Caddyfile --adapter caddyfile
Restart=always
RestartSec=5
[Install]
WantedBy=multi-user.target
EOF
sudo systemctl daemon-reload
sudo systemctl enable protein-lab-web >/dev/null 2>&1
sudo systemctl restart protein-lab-web
sleep 3
echo "Results page: $(cat "$LAB_HOME/url.txt")"

step "Done"
echo "Try:  lab targets"
echo "      lab dock kras-G12C"
echo "      lab fold insulin"
