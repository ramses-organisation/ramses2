#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from plot_backend import set_backend
import argparse
import os
import ramses as ram

parser = argparse.ArgumentParser(description="Compare the galaxy stellar mass functions of several runs and outputs from the clump catalogs")
parser.add_argument("nout", help="output numbers: 7, 3,5,7 or 3:7")
parser.add_argument("paths", nargs="+", help="run directories containing output_*")
parser.add_argument("--labels", nargs="+", help="legend labels, one per (run, output) pair")
parser.add_argument("--nbin", help="number of bins per dex")
parser.add_argument("--npart", help="minimum number of dark matter particles per host halo (default 100)")
parser.add_argument("--out", help="output a png image")
args = parser.parse_args()
no_display = set_backend()

def parse_nouts(s):
    # "7" -> [7], "3,5,7" -> [3,5,7], "3:7" -> [3,4,5,6,7]
    nouts = []
    for item in s.split(","):
        if ":" in item:
            n1, n2 = item.split(":")
            nouts += list(range(int(n1), int(n2)+1))
        else:
            nouts.append(int(item))
    return nouts

# One curve per (run, output) pair
nouts = parse_nouts(args.nout)
runs = [(nout, path) for path in args.paths for nout in nouts]
if args.labels and len(args.labels) != len(runs):
    print("Need one label per (run, output) pair: %d" % len(runs))
    exit()
if args.nbin==None:
    nbin=4
else:
    nbin=int(args.nbin)
npart_min = int(args.npart) if args.npart else 100

# Central galaxy stellar masses in Msol and comoving box volume in Mpc^3 for each run
masses = []
vols = []
redshifts = []
for nout, path in runs:
    print("Reading output number ",nout," in ",path)
    try:
        i=ram.rd_info(nout,path=path+"/")
        c=ram.rd_clump(nout,path=path+"/")
        s=ram.rd_part(nout,path=path+"/",prefix='star',peak=True)
    except FileNotFoundError as e:
        print("%s not found." % os.path.normpath(e.filename))
        exit()
    redshifts.append(1/i.aexp - 1)
    unit_m = i.unit_d * i.unit_l**3 / 2e33

    # Total stellar mass in each peak (peak id = clump index)
    inpeak = s.peak_id > 0
    pid, inv = np.unique(s.peak_id[inpeak], return_inverse=True)
    mpeak = np.bincount(inv, weights=s.mass[inpeak])

    # Match peaks to clumps in the catalog
    order = np.argsort(c.index)
    pos = np.clip(np.searchsorted(c.index, pid, sorter=order), 0, len(c.index)-1)
    found = c.index[order[pos]] == pid
    mstar = np.zeros(len(c.index))
    mstar[order[pos[found]]] = mpeak[found]

    # Central galaxy = maximum stellar mass over all clumps of the same halo
    hpos = order[np.searchsorted(c.index, c.halo, sorter=order)]
    mstar_max = np.zeros(len(c.index))
    np.maximum.at(mstar_max, hpos, mstar)

    # Halos are central clumps (index = parent = halo)
    halo = (c.index == c.parent) & (c.index == c.halo) & (c.npart >= npart_min)
    gal = halo & (mstar_max > 0)
    print("Halos with npart>=%d: N=%d  with stars: %d" % (npart_min, np.count_nonzero(halo), np.count_nonzero(gal)))
    masses.append(mstar_max[gal] * unit_m)
    vols.append((i.boxlen * i.unit_l / i.aexp / 3.08568e24)**3)

# Default labels: run path, redshift, or both
names = [os.path.basename(os.path.normpath(path)) for nout, path in runs]
if args.labels:
    labels = args.labels
elif len(nouts) == 1:
    labels = names
elif len(args.paths) == 1:
    labels = ["z=%.2f" % z for z in redshifts]
else:
    labels = ["%s z=%.2f" % (name, z) for name, z in zip(names, redshifts)]

# Common logarithmic bins
lmin = np.floor(np.log10(min([np.min(m) for m in masses]))*nbin)/nbin
lmax = np.ceil(np.log10(max([np.max(m) for m in masses]))*nbin)/nbin
bins = np.linspace(lmin, lmax, int(round((lmax-lmin)*nbin))+1)
bin_size = bins[1]-bins[0]
centers = 0.5*(bins[:-1]+bins[1:])

hists = [np.histogram(np.log10(m), bins=bins)[0] for m in masses]

# Summary and table, first run as reference
print()
for label, m in zip(labels, masses):
    print("%-12s N=%7d  Mtot=%10.4e Msol  M50=%10.4e  M90=%10.4e  Mmax=%10.4e" %
          (label, len(m), np.sum(m), np.percentile(m,50), np.percentile(m,90), np.max(m)))
print()
print("log10 M    " + "".join(["%12s" % l for l in labels]) +
      "".join(["%12s" % ("ratio "+str(k+1)) for k in range(1,len(labels))]))
for ib in range(len(centers)):
    line = "%6.2f     " % centers[ib] + "".join(["%12d" % h[ib] for h in hists])
    for h in hists[1:]:
        if hists[0][ib] > 0:
            line += "%12.3f" % (h[ib]/hists[0][ib])
        else:
            line += "%12s" % "-"
    print(line)

fig, ax1 = plt.subplots(figsize=(8, 4.8))

# More curves than the default color cycle: sample a colormap instead
if len(labels) > 10:
    ax1.set_prop_cycle(color=plt.cm.viridis(np.linspace(0, 1, len(labels))))

for label, h, vol in zip(labels, hists, vols):
    # Differential mass function per unit comoving volume
    with np.errstate(divide='ignore'):
        logphi = np.where(h > 0, np.log10(h/bin_size/vol), np.nan)
    ax1.step(centers, logphi, where='mid', label=label)

ax1.yaxis.set_major_locator(MultipleLocator(0.6))
ax1.set_ylabel(r'log$_{10}$ $\phi$ [Mpc$^{-3}$ dex$^{-1}$]')
ax1.legend(fontsize='small', ncol=1 if len(labels) <= 12 else 2,
           loc='upper left', bbox_to_anchor=(1.02, 1), borderaxespad=0)
ax1.set_xlabel(r'log$_{10}$ M$_{\rm star}$ [Msol]')
plt.tight_layout()

if args.out:
    plt.savefig(args.out)

if not no_display:
    plt.show()
