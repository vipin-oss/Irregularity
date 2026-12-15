for c in x12 x34; do for s in CLEVITE TC20; do OMP_NUM_THREADS=1 python3 figdata.py maps $c $s; done; done
echo MAPS_DONE
