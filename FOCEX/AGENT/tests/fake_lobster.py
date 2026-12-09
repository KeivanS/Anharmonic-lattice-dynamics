#!/usr/bin/env python3
"""Stand-in for the LOBSTER binary in the focex-agent tests (ELECTRONIC: lobster): writes lobsterout with a charge
spilling line and a one-bond ICOHPLIST.lobster, the files the agent checks. No COHPCAR (the COHP plots are then
skipped). Needs lobsterin and a WAVECAR in the current folder, as LOBSTER does."""
import os
import sys

if not (os.path.isfile('lobsterin') and os.path.isfile('WAVECAR')):
    print('fake lobster: no lobsterin or WAVECAR here')
    sys.exit(1)
open('lobsterout', 'w').write('LOBSTER v5.0.0 (fake)\nabs. charge spilling:   1.23%\nabs. total spilling:   2.34%\n'
                              'finished in 0 h 0 min 0 s 1 ms of wall time\n')
open('ICOHPLIST.lobster', 'w').write('  COHP#  atomMU  atomNU  distance  translation  ICOHP (eV) at E_fermi\n'
                                     '      1     Ar1     Ar1   3.81639   0 0 1   -0.01000\n')
print('fake lobster: lobsterout, ICOHPLIST.lobster')
