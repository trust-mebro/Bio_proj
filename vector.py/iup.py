#!/usr/bin/python3

import sys
import os
import iupred2a_lib

# --- FIX: Ensure PATH points to the folder where this script lives ---
# This allows the script to find the 'data' folder even if called from elsewhere.
SCRIPT_LOC = os.path.dirname(os.path.realpath(__file__))
PATH = SCRIPT_LOC

help_msg = """Usage: {} (options) (seqfile) (iupred type)
\tAvailable types: \"long\", \"short\", \"glob\"

Options
\t-d str   -   Location of data directory (default='./')
\t-a       -   Enable ANCHOR2 predition\n""".format(sys.argv[0])

if len(sys.argv) < 3: # Changed to 3 because it needs file and type
    sys.exit(help_msg)

if not os.path.isfile(sys.argv[-2]):
    sys.exit('Input sequence file not found at {}!\n{}'.format(sys.argv[-2], help_msg))

# Logic to handle the data directory location
if '-d' in sys.argv:
    PATH = sys.argv[sys.argv.index('-d') + 1]

# Verify the data folder exists relative to PATH
# IUPred2A requires a subfolder named 'data' containing the .mtt matrices
if not os.path.isdir(os.path.join(PATH, 'data')):
    sys.exit('Data directory not found at {}!\nMake sure the "data" folder is inside your "vector.py" directory.'.format(PATH))

if sys.argv[-1] not in ['short', 'long', 'glob']:
    sys.exit('Wrong iupred2 option {}!\n{}'.format(sys.argv[-1], help_msg))

# Pass the verified PATH to the library
# Note: Ensure iupred2a_lib is updated to use this PATH variable
sequence = iupred2a_lib.read_seq(sys.argv[-2])
iupred2_result = iupred2a_lib.iupred(sequence, sys.argv[-1])

if '-a' in sys.argv:
    anchor2_res = iupred2a_lib.anchor2(sequence)

print("""# IUPred2A: context-dependent prediction of protein disorder
# Prediction type: {}""".format(sys.argv[-1]))

if sys.argv[-1] == 'glob':
    print(iupred2_result[1])

if '-a' in sys.argv:
    print("# POS\tRES\tIUPRED2\tANCHOR2")
else:
    print("# POS\tRES\tIUPRED2")

for pos, residue in enumerate(sequence):
    print('{}\t{}\t{:.4f}'.format(pos + 1, residue, iupred2_result[0][pos]), end="")
    if '-a' in sys.argv:
        print("\t{:.4f}".format(anchor2_res[pos]), end="")
    print()