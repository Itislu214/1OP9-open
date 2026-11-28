#!/bin/bash
# Phase 6 依赖安装：解包 PyRosetta .conda（免 micromamba）+ import 验证
set -e
D=/mnt/workspace/AbAg_1OP9/downloads
P=/mnt/workspace/pyrosetta-pkg
mkdir -p "$P/pkgzip"
rm -rf "$P"/pkgzip/* "$P"/pyrosetta "$P"/lib "$P"/info "$P"/site-packages 2>/dev/null || true
unzip -o -q "$D"/pyrosetta_py311.conda -d "$P/pkgzip"
echo "== zip 内容:"; ls "$P/pkgzip"
tar --zstd -xf "$P"/pkgzip/pkg-*.tar.zst -C "$P"
echo "== 解包顶层:"; ls "$P"
PYTHONPATH=$P /mnt/workspace/AbAg_1OP9/venv_cpu/bin/python - <<'EOF'
import pyrosetta
pyrosetta.init("-mute all")
from pyrosetta.rosetta.utility import Version
print("PYROSETTA_OK", Version().version)
EOF
