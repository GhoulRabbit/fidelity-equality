"""Seeded finite-dimensional checks for the paper. Requires Python 3 and NumPy."""
import numpy as np


rng = np.random.default_rng(214508)
errors = []


def amplitude(rows, cols):
    a = rng.normal(size=(rows, cols)) + 1j * rng.normal(size=(rows, cols))
    return a / np.linalg.norm(a)


def state(a):
    return a @ a.conj().T


def trace_distance(x, y):
    return np.abs(np.linalg.eigvalsh(x - y)).sum() / 2


def root_fidelity(a, b):
    return np.linalg.svd(a.conj().T @ b, compute_uv=False).sum()


def record(value):
    errors.append(float(abs(value)))


def block_test(x, y, rho, sigma, distance):
    vals, vecs = np.linalg.eigh(rho - sigma)
    plus = vecs[:, vals > 1e-11]
    minus = vecs[:, vals < -1e-11]
    ep, em = state(plus), state(minus)
    ratio = np.sqrt((1 - distance) / (1 + distance))
    k = ratio * ep + em / ratio
    record(np.linalg.norm(sigma - k @ rho @ k))
    record(np.linalg.norm((np.eye(len(rho)) - ep - em) @ rho))
    record(root_fidelity(x, y) ** 2 + distance**2 - 1)


def round_pair(x, y):
    rho, sigma = state(x), state(y)
    left, _, right = np.linalg.svd(x.conj().T @ y, full_matrices=True)
    y = y @ (left @ right).conj().T
    f = root_fidelity(x, y)
    s = np.sqrt(1 - f**2)
    t = trace_distance(rho, sigma)
    a, b = np.sqrt((1 + s) / 2), np.sqrt((1 - s) / 2)
    u, v = (a * x - b * y) / s, (a * y - b * x) / s
    vals, vecs = np.linalg.eigh(rho - sigma)
    ep = state(vecs[:, vals > 1e-12])
    ug, vg = ep @ u, v - ep @ v
    leakage = np.linalg.norm(u - ug) ** 2 + np.linalg.norm(v - vg) ** 2
    record(leakage - (1 - t / s))
    ug, vg = ug / np.linalg.norm(ug), vg / np.linalg.norm(vg)
    xp, yp = a * ug + b * vg, b * ug + a * vg
    rp, sp = state(xp), state(yp)
    record(trace_distance(rp, sp) - s)
    record(root_fidelity(xp, yp) - f)
    actual = max(trace_distance(rho, rp), trace_distance(sigma, sp))
    record(max(0, actual - np.sqrt(max(0, 2 * (1 - t / s)))))
    block_test(xp, yp, rp, sp, s)


def main():
    count = 0
    for d in range(2, 9):
        for rank in (1, max(2, d // 2), d):
            for _ in range(4):
                x, y = amplitude(d, rank), amplitude(d, rank)
                round_pair(x, y)
                count += 1
    # A rank-two qutrit with distinct kernels, constructed as two amplitudes.
    a, b = np.sqrt(0.8), np.sqrt(0.2)
    u = np.array([[1, 0], [0, 0], [0, 0]], dtype=float)
    v = np.array([[0, 0], [1, 0], [0, 1]], dtype=float) / np.sqrt(2)
    x, y = a*u + b*v, b*u + a*v
    block_test(x, y, state(x), state(y), 0.6)
    assert np.linalg.matrix_rank(state(x)) == np.linalg.matrix_rank(state(y)) == 2
    assert np.linalg.norm(state(x) @ state(y) - state(y) @ state(x)) > 0.05
    for common in (0.0, 0.125, 0.5, 0.875, 1.0):
        p = np.array([common, 1-common, 0.0])
        q = np.array([common, 0.0, 1-common])
        record(0.5 * np.abs(p-q).sum() + np.sqrt(p*q).sum() - 1)
    assert max(errors) < 1e-9
    print(f"{count} purified pairs rounded in dimensions 2 through 8.")
    print("Checked a singular noncommuting qutrit example and five lower-equality cases.")
    print(f"Maximum numerical residual or bound violation: {max(errors):.3e}.")


def stability_checks():
    """Check Sections 4 and 5, including each measurement branch."""
    def root(h):
        u, v = np.linalg.eigh(h)
        return (v * np.sqrt(np.maximum(0, u))) @ v.conj().T

    def norm1(h):
        return np.linalg.svd(h, compute_uv=False).sum()

    def le(x,y):
        assert x <= y + 2e-9, (x,y)

    def close(x,y):
        assert abs(x-y) <= 2e-9, (x,y)

    def random_state(n):
        return 0.9*state(amplitude(n,n)) + 0.1*np.eye(n)/n

    branches = [0,0,0]
    for n in range(2,10):
        for j in range(80):
            rho = random_state(n)
            sig = random_state(n)
            if j%4==0:
                sig = 0.99*rho + 0.01*sig
            if j%4==1:
                rho = 1e-3*rho
                sig = 1e-3*sig
                rho[0,0] += 0.999
                sig[1,1] += 0.999
            if j%4==2 and n>=3:
                rho = 1e-3*rho
                sig = 1e-3*sig
                rho[0,0] += 0.499
                sig[1,1] += 0.499
                rho[-1,-1] += 0.5
                sig[-1,-1] += 0.5
            a = root(rho)
            ai = np.linalg.inv(a)
            k = ai @ root(a @ sig @ a) @ ai
            _,v = np.linalg.eigh(k)
            r = v.conj().T @ rho @ v
            z = v.conj().T @ sig @ v
            p,q = r.diagonal().real,z.diagonal().real
            f = norm1(a @ root(sig))
            close(f,np.sqrt(p*q).sum())
            t = trace_distance(r,z)
            delta = max(0.,t+f-1)
            P,Q = (p>4*q),(q>4*p)
            M = ~(P|Q)
            P,Q,M = [np.diag(b.astype(float)) for b in (P,Q,M)]
            le(np.trace(P@z+Q@r).real,delta)
            le(norm1(M@(r-z)@M),3*delta)
            def unit(x):
                return x/np.trace(x)
            if t<=3*delta:
                branches[0]+=1
                R=S=(r+z)/2
            elif not np.any(M):
                branches[1]+=1
                le(1-t,delta)
                R,S=unit(P@r@P),unit(Q@z@Q)
            else:
                branches[2]+=1
                C = unit(M@r@M)
                R = t*unit(P@r@P)+(1-t)*C
                S = t*unit(Q@z@Q)+(1-t)*C
                close(trace_distance(R,S),t)
                le(norm1(P@r@M),np.sqrt(delta)+np.sqrt(6*t*delta))
                le(norm1(Q@z@M),np.sqrt(delta)+np.sqrt(6*t*delta))
            le(max(trace_distance(R,r),trace_distance(S,z)),9*np.sqrt(delta))
            close(norm1(root(R)@root(S))+trace_distance(R,S),1.)
    assert min(branches)>0
    for a in np.linspace(0.001,0.499,499):
        x,y = np.diag([.5+a,.5-a]),np.eye(2)/2
        t = trace_distance(x,y)
        g = max(0.,1-norm1(root(x)@root(y))**2-t*t)
        if a>0.005:
            close(0.5*g**.25*np.sqrt(1-np.sqrt(g)),a/2)
        r = np.array([[.5,a,0],[a,.5,0],[0,0,0]])
        z = np.diag([.5,0,.5])
        close(norm1(r@z-z@r),a)
        close(norm1(root(r)@root(z)),.5)
        le(trace_distance(r,z)-.5,2*a*a)
    print("Lower-bound rounding tests (midpoint, orthogonal, three-block):", *branches)
    print("Checked the exact qubit modulus and the qutrit obstruction.")

if __name__ == "__main__":
    main()
    stability_checks()
