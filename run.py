from cypari import pari
import sys
pari.allocatemem(180000000)
for f in sys.argv[1:]:
    print('Running',f,flush=True)
    pari('read("'+f+'")')
