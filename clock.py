"""Finite-group bounds for INRIM IT-Yb1 / IT-CsF2. Python 3.10+ and NumPy."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np

DIGEST = '953807eb7366cafca9758c515d2815953a8f78ade81ed785eb616d798352fdbd'
LEFT, RIGHT, STEP = 3, 6, 0.0001  # cycles per day
N = round((RIGHT-LEFT)/STEP)
CENTERS = LEFT + (np.arange(N)+0.5)*STEP
DAY = 86400
HC = 4.135667696e-15  # Planck constant in eV s
RHO = 0.3*1.602176634e-10*1e6  # J per cubic meter
FIELD = np.sqrt(2*6.67430e-11*RHO/np.pi)/299792458  # Hz
WIDTH = 1e-6  # maximum RMS spectral displacement divided by carrier
SMALL_BALL = 0.034


def data(path):
    if sha256(Path(path).read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Expected the original Zenodo 8348328 ZIP archive")
    rows = []
    with ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            if not name.endswith('.dat'):
                continue
            a = np.loadtxt(archive.open(name), ndmin=2)
            a = a[a[:,2] > 0]
            tick = np.rint(a[:,0]*100).astype(int)
            assert np.max(abs(a[:,0]-tick/100)) < 1e-8
            rows.append((tick, a[:,1]*1e15, name))
    rows.sort(key=lambda r:r[0].min())
    dates = np.concatenate([r[0] for r in rows])
    y = np.concatenate([r[1] for r in rows])
    lengths = np.array([len(r[0]) for r in rows])
    starts = np.cumsum(lengths)-lengths
    # Group across both chains, even if a switch occurs on the same day.
    order = np.argsort(dates)
    group = np.empty_like(dates)
    group[order] = np.cumsum(np.r_[0,np.diff(dates[order]) >= 100])
    assert np.all(group == np.repeat(group[starts], lengths))
    assert np.all(np.diff(group[starts]) >= 0)
    blocks = np.r_[0, np.flatnonzero(np.diff(group[starts]))+1]
    assert (len(dates),len(np.unique(dates)),len(starts),len(blocks)) == (3937,3937,116,37)
    y -= np.repeat(np.add.reduceat(y,starts)/lengths, lengths)
    t = (dates-(dates.min()+dates.max())/2)/100
    return t, y, starts, lengths, blocks


def signs(nblock):
    return np.array([[(-1)**((j & b).bit_count()) for b in range(1,nblock+1)]
                     for j in range(64)],float)


def stats(t,y,starts,lengths,blocks,frequencies):
    # Real and imaginary components stand for cosine and sine, respectively.
    phasor = np.exp(2j*np.pi*frequencies[:,None]*t)
    def by_file(a):
        return np.add.reduceat(a,starts,axis=1)
    def by_block(a):
        return np.add.reduceat(a,blocks,axis=1)
    sums = by_file(phasor)
    score = by_block(by_file(phasor*y))
    trace = by_block(lengths-abs(sums)**2/lengths)
    anis = by_block(by_file(phasor*phasor)-sums**2/lengths)
    return score, trace, anis


def compute(inputs, freq=CENTERS, step=STEP):
    t, y, starts, lengths, blocks = inputs
    H = signs(len(blocks))
    masks = (1-H[1:])/2
    sizes = np.add.reduceat(lengths,blocks) @ masks.T
    assert min(sizes)>0
    curves, scans = [], []
    for lo in range(0,len(freq),256):
        f = freq[lo:lo+256]
        score, trace, anis = stats(*inputs,f)
        # Exact finite-group scan under the zero-signal null.
        scans.append(abs(score @ H.T) / np.sqrt(trace.sum(axis=1,keepdims=True)))
        g = abs(score @ masks.T)
        lam = (trace @ masks.T - abs(anis @ masks.T))/2
        # Each cell covers all frequencies within step/2, in cycles/day.
        drift = step/2*max(abs(t))
        answers = []
        for delay in (0,432,864):
            eps = 2*np.pi*(drift+(f+step/2)*delay/DAY)
            lower = np.sqrt(np.maximum(lam,0))-eps[:,None]*np.sqrt(sizes)
            den = np.sqrt(np.maximum(lam,0))*lower
            bound = np.divide(g,den,out=np.full_like(g,np.inf),where=den>0)
            answers.append(np.partition(bound,-3,axis=1)[:,-3])
        # Gaussian narrow-band field with the 864 s timing model.
        scales = 2*np.pi*(f+step/2)*WIDTH
        times = abs(t)+864/DAY
        sigma = scales*np.linalg.norm(times)/np.sqrt(2)
        eps_field = 2*np.pi*(drift+(f+step/2)*864/DAY)+scales*times.max()
        root = np.sqrt(np.maximum(lam,0))
        margin = root-eps_field[:,None]*np.sqrt(sizes)
        # If any subset is uninformative the stochastic envelope is infinite.
        ok = margin.min(axis=1) > sigma/np.sqrt(SMALL_BALL)
        halo = np.full(len(f), np.inf)
        k = np.sqrt(SMALL_BALL)-sigma[ok]/margin[ok].min(axis=1)
        halo[ok] = np.max(g[ok]/(root[ok]*margin[ok]),axis=1)/k
        answers.append(halo)
        curves.append(np.stack(answers,axis=1))
    return np.vstack(curves), np.vstack(scans)


def report(curves,scan,out):
    reference = scan.max(axis=0)
    p = int(np.sum(reference >= reference[0]))
    print('3937 bins | 116 file offsets | 37 sign blocks | 64 group elements')
    print(f'{N} cells from {LEFT} to {RIGHT} cycles/day, width {STEP}')
    print(f'grid null peak {CENTERS[scan[:,0].argmax()]:.5f} cycles/day | p = {p}/64')
    print('U in 1e-15 fractional units | D = sqrt(F) times absolute coupling combination')
    for a,b in [(3,4),(4,5),(5,6),(3,6)]:
        use = (CENTERS>a)&(CENTERS<b)
        for k,delay in enumerate((0,432,864)):
            u = curves[use,k]
            coupling = u*1e-15*(CENTERS[use]+STEP/2)/DAY/FIELD
            print(f'{a}-{b} delay {delay:3d}s | U max {u.max():.6f} median {np.median(u):.6f} | D max {coupling.max():.7g}')
        u = curves[use,3]
        coupling = u*1e-15*(CENTERS[use]+STEP/2)/DAY/FIELD
        print(f'{a}-{b} Gaussian  | U max {u.max():.6f} median {np.median(u):.6f} | D max {coupling.max():.7g}')
    print(f'mass band {LEFT*HC/DAY:.8g} to {RIGHT*HC/DAY:.8g} eV/c^2')
    if out:
        with open(out,'w',newline='') as stream:
            writer = csv.writer(stream,lineterminator='\n')
            writer.writerow(['left_cycles_day','right_cycles_day','U0_e-15','U432_e-15','U864_e-15','Ufield_e-15','D864','Dfield'])
            for f,u in zip(CENTERS,curves):
                # Round upward for display, not interval arithmetic.
                val = [*u,*(u[2:]*1e-15*(f+STEP/2)/DAY/FIELD)]
                writer.writerow([f'{f-STEP/2:.4f}',f'{f+STEP/2:.4f}']+
                                [f'{np.ceil(x*1e10)/1e10:.10f}' for x in val])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--csv',type=Path)
    args = parser.parse_args()
    report(*compute(data(args.archive)),args.csv)
