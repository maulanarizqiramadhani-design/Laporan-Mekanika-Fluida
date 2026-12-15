import argparse
import os
import numpy as np

# ----------------------------------------------------------------------------
# Parameter bawaan (ubah di sini atau lewat argumen baris perintah)
# ----------------------------------------------------------------------------
G = 9.81            # m/s^2     percepatan gravitasi
D_TANK = 0.50       # m         diameter tangki
CD = 0.60           # -         koefisien debit (lubang tepi tajam)
H0 = 1.00           # m         tinggi awal air (kasus dasar)
D_HOLE = 0.010      # m         diameter lubang (kasus dasar)
DT = 1.0            # s         langkah waktu (kasus dasar)
D_LIST = [0.005, 0.010, 0.020]   # m   variasi diameter lubang
H0_LIST = [0.5, 1.0, 1.5]        # m   variasi tinggi awal
OUT = "data"


# ----------------------------------------------------------------------------
# Fisika
# ----------------------------------------------------------------------------
def areas(D, d):
    """Mengembalikan luas tangki A dan luas lubang a (m^2)."""
    return np.pi * D**2 / 4.0, np.pi * d**2 / 4.0


def k_coeff(D, d, Cd, g=G, full_bernoulli=False):
    """k pada dh/dt = -k sqrt(h).  k = Cd (a/A) sqrt(2g) [/sqrt(1-(a/A)^2)]."""
    A, a = areas(D, d)
    k = Cd * (a / A) * np.sqrt(2.0 * g)
    if full_bernoulli:
        k /= np.sqrt(1.0 - (a / A) ** 2)
    return k


def t_empty(D, d, h0, Cd, g=G, full_bernoulli=False):
    """Waktu pengosongan analitik (s)."""
    return 2.0 * np.sqrt(h0) / k_coeff(D, d, Cd, g, full_bernoulli)


def h_analytic(t, D, d, h0, Cd, g=G):
    """Tinggi air analitik h(t); bernilai 0 setelah tangki kosong."""
    k = k_coeff(D, d, Cd, g)
    return np.maximum(np.sqrt(h0) - 0.5 * k * t, 0.0) ** 2


def q_of_h(h, D, d, Cd, g=G):
    """Debit volumetrik Q = Cd a sqrt(2 g h)  (m^3/s)."""
    _, a = areas(D, d)
    return Cd * a * np.sqrt(2.0 * g * np.maximum(h, 0.0))


def rhs(h, k):
    """dh/dt = -k sqrt(h)  (h dibatasi >= 0 agar akar tidak negatif)."""
    return -k * np.sqrt(max(h, 0.0))


# ----------------------------------------------------------------------------
# Integrator numerik
# ----------------------------------------------------------------------------
def euler(k, h0, dt, n):
    h = np.empty(n + 1)
    h[0] = h0
    for i in range(n):
        h[i + 1] = max(h[i] + dt * rhs(h[i], k), 0.0)
    return h


def rk4(k, h0, dt, n):
    h = np.empty(n + 1)
    h[0] = h0
    for i in range(n):
        y = h[i]
        k1 = rhs(y, k)
        k2 = rhs(y + 0.5 * dt * k1, k)
        k3 = rhs(y + 0.5 * dt * k2, k)
        k4 = rhs(y + dt * k3, k)
        h[i + 1] = max(y + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0, 0.0)
    return h


def save(name, header, data, out):
    path = os.path.join(out, name)
    np.savetxt(path, data, header=header, fmt="%.8e", comments="# ")
    print("  tulis", path)


# ----------------------------------------------------------------------------
# Eksperimen
# ----------------------------------------------------------------------------
def baseline(p):
    """Kasus dasar: analitik vs Euler vs RK4, galat, neraca volume."""
    D, d, h0, Cd, dt = p.D, p.d, p.h0, p.Cd, p.dt
    k = k_coeff(D, d, Cd, p.g)
    te = t_empty(D, d, h0, Cd, p.g)
    n = int(np.ceil(te / dt))
    t = dt * np.arange(n + 1)
    ha = h_analytic(t, D, d, h0, Cd, p.g)
    he = euler(k, h0, dt, n)
    hr = rk4(k, h0, dt, n)
    Qa = q_of_h(ha, D, d, Cd, p.g)
    Qr = q_of_h(hr, D, d, Cd, p.g)
    save("baseline.dat",
         "t[s] h_analitik[m] h_euler[m] h_rk4[m] Q_analitik[m3/s] Q_rk4[m3/s] "
         "galat_euler[m] galat_rk4[m]",
         np.column_stack([t, ha, he, hr, Qa, Qr, he - ha, hr - ha]), p.out)

    # uji konsistensi 1: neraca volume  integral(Q dt) = A h0
    A, _ = areas(D, d)
    V0 = A * h0
    Vout = np.trapezoid(Qr, t) if hasattr(np, "trapezoid") else np.trapz(Qr, t)
    # uji konsistensi 2: h turun monoton dan tidak negatif
    mono = bool(np.all(np.diff(hr) <= 1e-12) and np.all(hr >= 0))
    # galat pada [0, 0,9 t_e] (singularitas sqrt di h = 0)
    m = t <= 0.9 * te
    res = dict(k=k, te=te, n=n, V0=V0, Vout=Vout,
               vol_err_pct=100 * abs(Vout - V0) / V0, mono=mono,
               maxerr_euler=np.max(np.abs((he - ha)[m])),
               maxerr_rk4=np.max(np.abs((hr - ha)[m])),
               Q0=q_of_h(h0, D, d, Cd, p.g), v0=np.sqrt(2 * p.g * h0))
    return res


def sweep_time_series(p, values, kind):
    """Variasi pada grid waktu bersama: diameter lubang ('d') atau tinggi awal ('h0')."""
    cases = []
    for v in values:
        d = v if kind == "d" else p.d
        h0 = v if kind == "h0" else p.h0
        cases.append((d, h0, t_empty(p.D, d, h0, p.Cd, p.g)))
    tmax = max(c[2] for c in cases)
    t = np.linspace(0.0, 1.05 * tmax, 400)
    cols, hdr = [t], ["t[s]"]
    for d, h0, te in cases:
        k = k_coeff(p.D, d, p.Cd, p.g)
        # RK4 dengan langkah tetap kecil, lalu diinterpolasi ke grid bersama
        dt = 1.0
        n = int(np.ceil(1.05 * tmax / dt))
        tt = dt * np.arange(n + 1)
        hh = rk4(k, h0, dt, n)
        cols.append(np.interp(t, tt, hh))
        cols.append(q_of_h(cols[-1], p.D, d, p.Cd, p.g) * 1e6)   # mL/s
        lab = f"{d*100:.1f}cm" if kind == "d" else f"{h0:.1f}m"
        hdr += [f"h_{lab}[m]", f"Q_{lab}[mL/s]"]
    save(f"vary_{kind}.dat", " ".join(hdr), np.column_stack(cols), p.out)
    return cases


def grid_table(p):
    """Grid 3x3 waktu pengosongan analitik, plus pemeriksaan RK4 pada 0,5 t_e."""
    rows = []
    for d in D_LIST:
        for h0 in H0_LIST:
            te = t_empty(p.D, d, h0, p.Cd, p.g)
            k = k_coeff(p.D, d, p.Cd, p.g)
            n = int(round(0.5 * te / 1.0))
            hr = rk4(k, h0, 1.0, n)[-1]
            ha = h_analytic(n * 1.0, p.D, d, h0, p.Cd, p.g)
            rows.append((d, h0, te, abs(hr - ha)))
    save("grid_tempty.dat", "d[m] h0[m] t_kosong[s] galat_rk4_di_setengah[m]",
         np.array(rows), p.out)
    return rows


def convergence(p):
    """Galat terhadap langkah waktu pada t = 0,5 t_e untuk Euler dan RK4."""
    k = k_coeff(p.D, p.d, p.Cd, p.g)
    te = t_empty(p.D, p.d, p.h0, p.Cd, p.g)
    t_check = 0.5 * te
    dts = np.array([256, 128, 64, 32, 16, 8, 4, 2, 1, 0.5])
    rows = []
    for dt in dts:
        n = int(round(t_check / dt))
        tc = n * dt
        ha = h_analytic(tc, p.D, p.d, p.h0, p.Cd, p.g)
        e_e = abs(euler(k, p.h0, dt, n)[-1] - ha)
        e_r = abs(rk4(k, p.h0, dt, n)[-1] - ha)
        rows.append((dt, e_e, max(e_r, 1e-17)))
    rows = np.array(rows)
    save("convergence.dat", "dt[s] galat_euler[m] galat_rk4[m]", rows, p.out)
    # orde teramati dari kemiringan log-log (RK4: hanya galat di atas round-off)
    ord_e = np.polyfit(np.log(rows[:, 0]), np.log(rows[:, 1]), 1)[0]
    mask = rows[:, 2] > 1e-13
    ord_r = np.polyfit(np.log(rows[mask, 0]), np.log(rows[mask, 2]), 1)[0]
    return ord_e, ord_r


def validity(p):
    """Torricelli (A >> a) vs Bernoulli lengkap, saat d/D membesar."""
    ratios = np.linspace(0.02, 0.9, 60)
    rows = []
    for r in ratios:
        d = r * p.D
        t_t = t_empty(p.D, d, p.h0, p.Cd, p.g)
        t_b = t_empty(p.D, d, p.h0, p.Cd, p.g, full_bernoulli=True)
        rows.append((r, t_t, t_b, 100 * (t_t - t_b) / t_b))
    rows = np.array(rows)
    save("validity.dat", "d_per_D t_torricelli[s] t_bernoulli[s] selisih_rel[%]",
         rows, p.out)
    # d/D terkecil dengan selisih Torricelli > 1 %
    idx = np.argmax(rows[:, 3] > 1.0)
    return rows[idx, 0]


def dec(x, fmt):
    """Format angka dengan koma desimal untuk LaTeX."""
    s = format(x, fmt)
    if "e" in s:
        m, e = s.split("e")
        return "\\ensuremath{" + m.replace(".", "{,}") + "\\times10^{" + str(int(e)) + "}}"
    return s.replace(".", "{,}")


def write_tex(p, res, cases_d, cases_h, grid, orders, r1pct):
    path = os.path.join(p.out, "results_table.tex")
    with open(path, "w") as f:
        def mac(name, val):
            f.write(f"\\newcommand{{\\{name}}}{{{val}}}\n")
        mac("resK", dec(res['k'], ".5f"))
        mac("resTe", dec(res['te'], ".0f"))
        mac("resTeMin", dec(res['te']/60, ".1f"))
        mac("resQ", dec(res['Q0']*1e6, ".1f"))
        mac("resV", dec(res['v0'], ".2f"))
        mac("resEulerErr", dec(res['maxerr_euler']*1e3, ".2f"))
        mac("resRKErr", dec(res['maxerr_rk4'], ".1e"))
        mac("resVolErr", dec(res['vol_err_pct'], ".3f"))
        mac("resOrderE", dec(orders[0], ".2f"))
        mac("resOrderR", dec(orders[1], ".2f"))
        mac("resRatioOnePct", dec(r1pct, ".2f"))
        f.write("\\newcommand{\\gridrows}{%\n")
        for d, h0, te, er in grid:
            f.write(f"{dec(d*100, '.1f')} & {dec(h0, '.1f')} & {dec(te, '.0f')} & "
                    f"{dec(te/60, '.1f')} & {dec(er, '.1e')} \\\\\n")
        f.write("}\n")
    print("  tulis", path)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Analisis pengosongan tangki (Torricelli)")
    ap.add_argument("--D", type=float, default=D_TANK, help="diameter tangki [m]")
    ap.add_argument("--d", type=float, default=D_HOLE, help="diameter lubang [m]")
    ap.add_argument("--h0", type=float, default=H0, help="tinggi awal [m]")
    ap.add_argument("--Cd", type=float, default=CD, help="koefisien debit")
    ap.add_argument("--g", type=float, default=G, help="gravitasi [m/s^2]")
    ap.add_argument("--dt", type=float, default=DT, help="langkah waktu [s]")
    ap.add_argument("--out", default=OUT, help="folder keluaran")
    p = ap.parse_args()
    os.makedirs(p.out, exist_ok=True)

    print("Kasus dasar ...")
    res = baseline(p)
    print("Variasi diameter lubang ...")
    cases_d = sweep_time_series(p, D_LIST, "d")
    print("Variasi tinggi awal ...")
    cases_h = sweep_time_series(p, H0_LIST, "h0")
    print("Grid parameter 3x3 ...")
    grid = grid_table(p)
    print("Studi konvergensi ...")
    orders = convergence(p)
    print("Studi validitas (Torricelli vs Bernoulli lengkap) ...")
    r1 = validity(p)
    write_tex(p, res, cases_d, cases_h, grid, orders, r1)

    print("\n=== RINGKASAN ===")
    print(f"k = {res['k']:.5f} m^0,5/s   t_kosong = {res['te']:.1f} s "
          f"({res['te']/60:.1f} menit)")
    print(f"Kecepatan keluar awal {res['v0']:.3f} m/s, Q0 = {res['Q0']*1e6:.2f} mL/s")
    print(f"galat maks pada [0, 0,9 t_e]:  Euler {res['maxerr_euler']:.3e} m, "
          f"RK4 {res['maxerr_rk4']:.3e} m")
    print(f"Galat neraca volume: {res['vol_err_pct']:.4f} %   "
          f"monoton: {res['mono']}")
    print(f"Orde teramati: Euler {orders[0]:.2f}, RK4 {orders[1]:.2f}")
    print(f"Galat Torricelli > 1% bila d/D > {r1:.2f}")


if __name__ == "__main__":
    main()