# Run by pixi when it activates the environment (see pixi.toml).
# Puts LFortran on the path: the build in LFORTRAN_HOME, or ~/opt/lfortran/current.

lfortran_home="${LFORTRAN_HOME:-$HOME/opt/lfortran/current}"
if [ -x "$lfortran_home/bin/lfortran" ]; then
   export PATH="$lfortran_home/bin:$PATH"
else
   echo "fortMPM: no LFortran in $lfortran_home. Only needed for the lfortran tasks. Set LFORTRAN_HOME" >&2
fi
unset lfortran_home

export LFORTRAN_OPENMP_LIB_DIR="$CONDA_PREFIX/lib"
