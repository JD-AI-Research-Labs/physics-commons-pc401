"""Cross-check clock.py on the original design and on simulated observations."""
import sys
import numpy as np
from clock import CENTERS, STEP, DAY, data, compute, signs


def main(archive):
    t, y, starts, lengths, blocks = data(archive)
    labels = np.repeat(np.cumsum(np.isin(np.arange(len(starts)),blocks))-1, lengths)
    H = signs(len(blocks))
    for j in range(len(H)):
        assert np.array_equal(H * H[j], H[np.arange(len(H)) ^ j])

    def center(v):
        return np.concatenate([r - r.mean(axis=0) for r in np.split(v,starts[1:])])

    cells = CENTERS[[0, 2017, 9999, 11013, 18417, 29787, -1]]
    curves, scans = compute((t,y,starts,lengths,blocks), cells)
    indicator = H[:,labels]
    for f, curve, scan in zip(cells,curves,scans):
        phase = 2*np.pi*f*t
        X = center(np.column_stack((np.cos(phase), np.sin(phase))))
        ref = np.linalg.norm((indicator*y)@X,axis=1)/np.linalg.norm(X)
        np.testing.assert_allclose(scan, ref, rtol=2e-10, atol=2e-10)
        num, sv, size = [], [], []
        for mask in indicator[1:] < 0:
            num.append(np.linalg.norm(X[mask].T@y[mask]))
            sv.append(np.linalg.svd(X[mask],compute_uv=False)[-1])
            size.append(mask.sum())
        sv = np.array(sv)
        for k, delay in enumerate((0,432,864)):
            eps = 2*np.pi*(max(abs(t))*STEP/2+(f+STEP/2)*delay/DAY)
            direct = sorted(num/(sv*(sv-eps*np.sqrt(size))))[-3]
            np.testing.assert_allclose(curve[k],direct,rtol=2e-10)
        rms = 2*np.pi*(f+STEP/2)*1e-6*(abs(t)+.01)
        margins = sv-(eps+max(rms))*np.sqrt(size)
        penalty = np.sqrt(.034)-np.sqrt(rms@rms/2)/min(margins)
        direct = max(num/(sv*margins))/penalty
        np.testing.assert_allclose(curve[3],direct,rtol=2e-10)

    # Real centered data serve as a fixed, correlated error template. Test all
    # 64 elements of its sign orbit. Inject at both extremes of the band.
    rng = np.random.default_rng(401)
    for i, side in [(0,-1),(-1,1)]:
        a = 4.0
        delay = rng.choice([-864,864],size=len(t))
        signal = a*np.cos(2*np.pi*(cells[i]+side*STEP/2)*(t+delay/DAY)+0.87)
        offset = np.repeat(rng.normal(size=len(starts)),lengths)
        values = []
        for h in indicator:
            z = center(signal+offset+y*h)
            U, _ = compute((t,z,starts,lengths,blocks),np.array([cells[i]]))
            values.append(U[0,2])
        assert sum(u >= a for u in values) >= 61
        print(f'{cells[i]+side*STEP/2:.2f} cycles/day injection, coverage on orbit {sum(u >= a for u in values)}/64')
    print('PASS: Walsh closure, seven explicit SVD and score checks, two injection orbits')


if __name__ == '__main__':
    main(sys.argv[1])
