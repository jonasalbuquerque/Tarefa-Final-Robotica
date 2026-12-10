"""
Exercicios de programacao - Tarefa Final - Introdução a Robótica
Aluno: Jonas Albuquerque Araújo
Matrícula: 404213
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

L1 = L2 = 0.5
DTOR = np.pi/180
LIM = 2.96 

def utoi(u):            
    c, s = np.cos(u[2]*DTOR), np.sin(u[2]*DTOR)
    return np.array([[c, -s, u[0]], [s, c, u[1]], [0, 0, 1.]])

def itou(T):              
    return np.array([T[0, 2], T[1, 2], np.degrees(np.arctan2(T[1, 0], T[0, 0]))])

def tinvert(T):
    R = T[:2, :2]; p = T[:2, 2]
    Ti = np.eye(3); Ti[:2, :2] = R.T; Ti[:2, 2] = -R.T @ p
    return Ti

def veltrans(brela, vrela):
    w = vrela[2]; px, py = brela[0, 2], brela[1, 2]
    R = brela[:2, :2]
    v = R.T @ (np.array([vrela[0] - py*w, vrela[1] + px*w])) 
    return np.array([v[0], v[1], w])

def jacobian(th):
    s3, c3 = np.sin(th[2]), np.cos(th[2])
    s23, c23 = np.sin(th[1]+th[2]), np.cos(th[1]+th[2])
    return np.array([[L2*s3 + L1*s23, L2*s3, 0.],
                     [L2*c3 + L1*c23, L2*c3, 0.],
                     [1., 1., 1.]])

def kin(th):         
    b = th.sum()
    c, s = np.cos(b), np.sin(b)
    return np.array([[c, -s, L1*np.cos(th[0]) + L2*np.cos(th[0]+th[1])],
                     [s, c, L1*np.sin(th[0]) + L2*np.sin(th[0]+th[1])],
                     [0, 0, 1.]])

def wrap(a):
    return (a + np.pi) % (2*np.pi) - np.pi

def invkin(Tw, current):
    x, y, phi = Tw[0, 2], Tw[1, 2], np.arctan2(Tw[1, 0], Tw[0, 0])
    c2 = (x*x + y*y - L1**2 - L2**2)/(2*L1*L2)
    if abs(c2) > 1: return None, None, False
    s2 = np.sqrt(1 - c2*c2)
    sols = []
    for sg in (+1, -1):
        t2 = np.arctan2(sg*s2, c2)
        t1 = np.arctan2(y, x) - np.arctan2(L2*sg*s2, L1 + L2*c2)
        sols.append(np.array([wrap(t1), wrap(t2), wrap(phi - t1 - t2)]))
    ok = [np.all(np.abs(s) <= LIM) for s in sols]
    if not any(ok): return None, None, False
    if ok[0] and not ok[1]: sols[1] = sols[0]
    if ok[1] and not ok[0]: sols[0] = sols[1]
    d = [np.abs(s - current).sum() for s in sols] 
    near, far = (sols[0], sols[1]) if d[0] <= d[1] else (sols[1], sols[0])
    return near, far, True

T_W_T = utoi([0.1, 0.2, 30.0])  
T_B_S = utoi([0.0, 0.0, 0.0])    

def solve(Ts_t, current):       
    T_B_W = T_B_S @ Ts_t @ tinvert(T_W_T)
    return invkin(T_B_W, current)

def where(th):             
    return tinvert(T_B_S) @ kin(th) @ T_W_T

def parte5():
    Tst = utoi([0.6, -0.3, 45.0])
    thd = np.array([20., -10., 12.])*DTOR
    near, far, ok = solve(Tst, np.zeros(3))
    out = []
    for nome, th in (("near", near), ("far", far)):
        vw = jacobian(th) @ thd             
        vt = veltrans(T_W_T, vw)             
        vt[2] = np.degrees(vt[2])
        out.append((nome, np.degrees(th), jacobian(th), vw, vt, itou(where(th))))
    return out

def cubcoef(th0, thf, thd0, thdf, T):
    return np.array([th0, thd0,
                     3*(thf - th0)/T**2 - 2*thd0/T - thdf/T,
                    -2*(thf - th0)/T**3 + (thdf + thd0)/T**2])

def via_velocities(P, T, sign_rule=True):
    n = len(P); V = np.zeros_like(P)
    for i in range(1, n-1):
        s1 = (P[i]-P[i-1])/T; s2 = (P[i+1]-P[i])/T
        V[i] = 0.5*(s1+s2)
        if sign_rule: V[i] = np.where(s1*s2 > 0, V[i], 0.0)
    return V

def parte7(T=3.0, fs=40.0, sign_rule=True):
    vias = [[0.758, 0.173, 0.0], [0.6, -0.3, 45.0], [-0.4, 0.3, 120.0], [0.758, 0.173, 0.0]]
    th = []; cur = np.zeros(3)
    for v in vias:
        near, far, ok = solve(utoi(v), cur)
        assert ok, f"sem solucao para {v}"
        th.append(near); cur = near
    th = np.array(th)
    V = via_velocities(th, T, sign_rule)
    nseg = len(vias)-1
    t = np.arange(0, nseg*T + 1e-9, 1/fs)
    q = np.zeros((len(t), 3)); qd = np.zeros_like(q); qdd = np.zeros_like(q)
    for k, tk in enumerate(t):
        i = min(int(tk//T), nseg-1); tp = tk - i*T
        for j in range(3):
            c = cubcoef(th[i, j], th[i+1, j], V[i, j], V[i+1, j], T)
            q[k, j] = c[0] + c[1]*tp + c[2]*tp**2 + c[3]*tp**3
            qd[k, j] = c[1] + 2*c[2]*tp + 3*c[3]*tp**2
            qdd[k, j] = 2*c[2] + 6*c[3]*tp
    cart = np.array([itou(where(x)) for x in q])
    return vias, th, V, t, q, qd, qdd, cart

if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)
    print("== Parte 5, Ex.1 teste ==")
    print(veltrans(T_W_T, np.array([1., 0.5, 0.3])))
    print("== Parte 5, Ex.2: verificacao do Jacobiano por diferencas finitas ==")
    th = np.array([0.3, -0.7, 0.5]); h = 1e-6
    Jn = np.zeros((3, 3))
    for j in range(3):
        d = np.zeros(3); d[j] = h
        T1, T0 = kin(th+d), kin(th-d)
        dp = (T1[:2, 2]-T0[:2, 2])/(2*h)
        Jn[:2, j] = kin(th)[:2, :2].T @ dp; Jn[2, j] = 1
    print(np.abs(Jn-jacobian(th)).max())
    print("== Parte 5, Ex.3 ==")
    for r in parte5(): print(r[0], "theta[deg]=", r[1], "\n 3v=", r[3], "\n Tv=", r[4], "\n check where:", r[5])
    print("== Parte 7 ==")
    for sr in (True, False):
        vias, th, V, t, q, qd, qdd, cart = parte7(sign_rule=sr)
        print("sign_rule", sr); print("theta[deg]\n", np.degrees(th)); print("thdot[deg/s]\n", np.degrees(V))
        print("max|qd| deg/s", np.degrees(np.abs(qd).max(0)), "max|qdd|", np.degrees(np.abs(qdd).max(0)))
        print("cart ends", cart[0], cart[-1])
