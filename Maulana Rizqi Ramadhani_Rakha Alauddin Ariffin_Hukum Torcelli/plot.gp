set terminal pdfcairo enhanced font "Helvetica,10" size 5.2in,3.4in linewidth 1.5
set decimalsign ","
set grid lt 1 lc rgb "#d8d8d8" lw 0.6
set key top right box opaque
set tics out nomirror
set border 3

c1 = "#1b6ca8"; c2 = "#d1495b"; c3 = "#2a9d4b"; c4 = "#e08e0b"

# ------------------------------------------------------------ Gambar 1
set output "figures/fig1_baseline.pdf"
set xlabel "Waktu t (s)"
set ylabel "Tinggi air h (m)"
set xrange [0:*]; set yrange [0:1.05]
plot "data/baseline.dat" u 1:2 w l lw 2.5 lc rgb "#222222" t "Analitik", \
     "" u 1:3 every 100 w p pt 6 ps 0.7 lc rgb c2 t "Euler (\Delta t = 1 s)", \
     "" u 1:4 every 100::50 w p pt 4 ps 0.7 lc rgb c1 t "RK4 (\Delta t = 1 s)"

# ------------------------------------------------------------ Gambar 2
set output "figures/fig2_error.pdf"
set xlabel "Waktu t (s)"
set ylabel "|h_{num} - h_{analitik}| (m)"
set logscale y; set format y "10^{%T}"
set yrange [1e-17:1e-2]
set key bottom right
plot "data/baseline.dat" u 1:(abs($7)+1e-17) w l lw 2 lc rgb c2 t "Euler", \
     "" u 1:(abs($8)+1e-17) w l lw 2 lc rgb c1 t "RK4"
unset logscale y; set format y "%g"

# ------------------------------------------------------------ Gambar 3
set output "figures/fig3_vary_d.pdf"
set size 1,1
set multiplot layout 1,2 title "Pengaruh diameter lubang (D_{tangki} = 0,5 m, h_0 = 1 m)" font ",10"
set key top right noopaque nobox
set xlabel "t (s)"; set ylabel "h (m)"
set xrange [0:*]; set yrange [0:1.05]
plot "data/vary_d.dat" u 1:2 w l lw 2 lc rgb c1 t "d = 0,5 cm", \
     "" u 1:4 w l lw 2 lc rgb c3 t "d = 1,0 cm", \
     "" u 1:6 w l lw 2 lc rgb c2 t "d = 2,0 cm"
set ylabel "Q (mL/s)"
set yrange [0:*]
plot "data/vary_d.dat" u 1:3 w l lw 2 lc rgb c1 t "d = 0,5 cm", \
     "" u 1:5 w l lw 2 lc rgb c3 t "d = 1,0 cm", \
     "" u 1:7 w l lw 2 lc rgb c2 t "d = 2,0 cm"
unset multiplot

# ------------------------------------------------------------ Gambar 4
set output "figures/fig4_vary_h0.pdf"
set multiplot layout 1,2 title "Pengaruh tinggi awal (D_{tangki} = 0,5 m, d = 1 cm)" font ",10"
set xlabel "t (s)"; set ylabel "h (m)"
set xrange [0:*]; set yrange [0:1.6]
plot "data/vary_h0.dat" u 1:2 w l lw 2 lc rgb c1 t "h_0 = 0,5 m", \
     "" u 1:4 w l lw 2 lc rgb c3 t "h_0 = 1,0 m", \
     "" u 1:6 w l lw 2 lc rgb c2 t "h_0 = 1,5 m"
set ylabel "Q (mL/s)"
set yrange [0:*]
plot "data/vary_h0.dat" u 1:3 w l lw 2 lc rgb c1 t "h_0 = 0,5 m", \
     "" u 1:5 w l lw 2 lc rgb c3 t "h_0 = 1,0 m", \
     "" u 1:7 w l lw 2 lc rgb c2 t "h_0 = 1,5 m"
unset multiplot

# ------------------------------------------------------------ Gambar 5
set output "figures/fig5_convergence.pdf"
set xlabel "Langkah waktu \Delta t (s)"
set ylabel "|galat| pada t = 0,5 t_e (m)"
set logscale xy; set format xy "10^{%T}"
set xrange [0.3:400]; set yrange [1e-16:1]
set key top left
plot "data/convergence.dat" u 1:2 w lp lw 2 pt 6 lc rgb c2 t "Euler", \
     "" u 1:3 w lp lw 2 pt 4 lc rgb c1 t "RK4", \
     5e-4*x   w l dt 2 lc rgb "#888888" t "kemiringan 1", \
     3e-12*x**4 w l dt 4 lc rgb "#888888" t "kemiringan 4"
unset logscale; set format xy "%g"

# ------------------------------------------------------------ Gambar 6
set output "figures/fig6_validity.pdf"
set xlabel "Rasio diameter lubang terhadap tangki d/D"
set ylabel "Selisih relatif t_e (%)"
set xrange [0:0.9]; set yrange [0:*]
set key top left
plot "data/validity.dat" u 1:4 w l lw 2.5 lc rgb c1 t "Torricelli vs Bernoulli lengkap", \
     1 w l dt 2 lc rgb c2 t "Batas 1 %"

# ------------------------------------------------------------ Gambar 7
set output "figures/fig7_tempty.pdf"
set xlabel "Diameter lubang d (cm)"
set ylabel "Waktu pengosongan t_e (menit)"
set logscale xy; set format xy "%g"
set xrange [0.4:2.5]; set yrange [3:200]
set key top right
set xtics (0.5,1,2)
set mxtics 5
plot "data/grid_tempty.dat" u ($1*100):($3/60) every 3::0 w lp lw 2 pt 6 lc rgb c1 t "h_0 = 0,5 m", \
     "" u ($1*100):($3/60) every 3::1 w lp lw 2 pt 4 lc rgb c3 t "h_0 = 1,0 m", \
     "" u ($1*100):($3/60) every 3::2 w lp lw 2 pt 8 lc rgb c2 t "h_0 = 1,5 m"
unset output