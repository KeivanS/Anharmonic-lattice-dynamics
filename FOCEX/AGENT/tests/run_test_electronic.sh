#!/bin/bash
# Test of the ELECTRONIC steps (bands, DOS, ELF, LOBSTER) without VASP: fake_vasp.py writes dummy EIGENVAL, DOSCAR,
# ELFCAR, CHGCAR, WAVECAR; fake_lobster.py stands in for LOBSTER. Checks the plumbing (inputs, copy_from_scf.sh,
# order, cleaning, plots), not the physics. DFT only: STOP_AFTER: electronic.
#   ./run_test_electronic.sh [workdir]
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PY:-$HOME/myenv/bin/python}
W=${1:-$(mktemp -d)}
mkdir -p "$W"; cd "$W"
printf '#!/bin/bash\nexec %s -I %s "$@"\n' "$PY" "$HERE/fake_vasp.py" > fake_vasp; chmod +x fake_vasp
printf '#!/bin/bash\nexec %s -I %s "$@"\n' "$PY" "$HERE/fake_lobster.py" > fake_lobster; chmod +x fake_lobster
"$PY" -I - <<'EOF'
import numpy as np
a = 2**(1/6) * 3.40 * np.sqrt(2)
P = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]) * a
open('POSCAR', 'w').write('Ar fcc (nearest-neighbour LJ)\n1.0\n' +
    ''.join('  %.12f %.12f %.12f\n' % tuple(v) for v in P) + 'Ar\n1\nDirect\n  0.0 0.0 0.0\n')
EOF
cat > focex-agent-instructions.txt <<EOF
Project: ArEl
RANKS: 1 1 0 0 0 0 0 0
FUNCTIONAL: PBE
MPI: 1
DFPT: off
ELECTRONIC: ${ELECTRONIC:-bands dos elf lobster}
LOBSTER_X: $W/fake_lobster
STOP_AFTER: electronic
INCAR_bands
NELM = 77
INCAR_bands_END
INCAR_elf
NELM = 66
INCAR_elf_END
EOF
export VASP_STD="$W/fake_vasp" MPI_NP=1
"$PY" "$HERE/../focex-agent.py" --profile workstation --force
printf '   TITEL  = PAW_PBE Ar 07Sep2000 (dummy for the fake-VASP test)\n   ENMAX  =  266.000; ENMIN  =  199.500 eV\n   ZVAL   =    8.000    mass and valenz\n   VRHFIN =Ar: s p\n' > ArEl/POTCAR
"$PY" "$HERE/../focex-agent.py" run "$W/ArEl" || echo "focex-agent run returned $? (see $W/ArEl/report.log)"
grep -E "=== .* -- (OK|FAILED|stopped)" ArEl/report.log | sed 's/^\[[^]]*\] //' | cut -c1-300
grep -H "NELM" ArEl/08_bands/INCAR ArEl/09_dos/INCAR ArEl/10_elf/INCAR
for d in 02_scf 08_bands 09_dos 10_elf 11_lobster; do echo "$d: $(cd ArEl/$d 2>/dev/null && ls | tr '\n' ' ')"; done
echo "test folder: $W"
