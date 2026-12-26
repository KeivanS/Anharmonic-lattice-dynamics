# kappa.plt -- THERMACOND plots (2026-11-09), filled and run by allplots in a THERMACOND folder (NAME = material):
#   kappa_T-NAME.pdf               the thermal conductivity versus T: RTA, full solution, Wigner (P + C)
#   kappa_T_isotopes-NAME.pdf      Wigner (RTA + C) and Wigner full (full + C) versus T, without and with isotope
#                                  scattering (THERMACOND 2.4: second solution in isotopes/ or isotopes_defects/)
#   kappa_wigner_modes-NAME.pdf    Wigner kappa from the lowest bands, stacked: TA1, TA1+TA2, TA1+TA2+LA, all
#   kappa_cumul_mfp_T<T>-NAME.pdf  cumulative kappa versus mean free path, one file per temperature
#   kappa_cumul_freq_T<T>-NAME.pdf cumulative kappa versus frequency, one file per temperature
#   scattering_rates_T<T>-NAME.pdf scattering rates 1/tau versus frequency (tau_RTA.dat), one file per temperature
# 'Wigner full' (THERMACOND 2.3, 2026-12-09) = full solution + kappa_C: drawn only when the files have its columns
# Every curve is the average (xx+yy+zz)/3. Data (THERMACOND 2.2): kappa_summary.dat (T, RTA avg xx yy zz,
# full avg xx yy zz, Wigner avg xx yy zz), kappa_wigner_modes.dat (T, then avg xx yy zz of TA1, TA1+TA2,
# TA1+TA2+LA, all), kappa_cumul_mfp_T*.dat (mfp RTA, RTA avg xx yy zz, mfp eff, full avg xx yy zz, mfp RTA,
# Wigner avg xx yy zz), kappa_cumul_freq_T*.dat (omega 1/cm, THz, RTA avg xx yy zz, full ..., Wigner ...); since
# 2.3 each ends with Wigner full (summary col 14, mfp cols 16 and 17, freq col 15). tau_RTA.dat: T, ibz, k(3), mode,
# omega (1/cm), n0, tau_N, tau_U, tau (s; tau = 1/(sum of all rates), elastic ones included).
# number of data columns of a file (0 if none): decides whether the Wigner full curve is drawn
ncol(f) = int(system("awk '!/^ *#/ && NF>0 {print NF; exit}' ".f." 2>/dev/null; echo"))
set term pdfcairo font 'Arial,12' size 5.5in,4in
set grid
set key top right

set output 'kappa_T-NAME.pdf'
set title 'NAME: thermal conductivity, (xx+yy+zz)/3'
set xlabel 'T (K)'
set ylabel 'kappa (W/mK)'
wf = (ncol('kappa_summary.dat') >= 17)
plot 'kappa_summary.dat' u 1:2 w lp pt 7 ps 0.6 lw 2 t 'RTA', \
     ''                  u 1:6 w lp pt 5 ps 0.6 lw 2 t 'full solution', \
     ''                  u 1:10 w lp pt 9 ps 0.6 lw 2 t 'Wigner (P + C)', \
     ''                  u 1:(wf ? $14 : 1/0) w lp pt 11 ps 0.6 lw 2 dt 2 t (wf ? 'Wigner full (full + C)' : '')

# without / with isotope scattering (user, 2026-12-26): THERMACOND 2.4 writes the three-phonon solution here and the
# one with isotopes (+ the defects of latdyn.params line 11) under the same names in isotopes/ or isotopes_defects/.
# Drawn in the run folder when such a kappa_summary.dat is there and not older than this folder's (else it is left
# from an earlier run): Wigner = RTA + kappa_C (col 10) and Wigner full = full solution + kappa_C (col 14); solid =
# three-phonon only, dashed = with the elastic scattering; logarithmic kappa axis.
sub = system("f=$(ls -t isotopes*/kappa_summary.dat 2>/dev/null | head -1); [ -n \"$f\" ] && [ ! \"$f\" -ot kappa_summary.dat ] && dirname \"$f\"")
if (strlen(sub) > 0) {
   fs = sub.'/kappa_summary.dat'
   wi = (sub eq 'isotopes') ? 'with isotopes' : 'with isotopes + defects'
   wf2 = wf && (ncol(fs) >= 17)
   set output 'kappa_T_isotopes-NAME.pdf'
   set title 'NAME: kappa without and with isotope scattering'
   set logscale y
   plot 'kappa_summary.dat' u 1:10 w lp pt 7 ps 0.6 lw 2 lc rgb '#2171b5' t 'RTA + Wigner, no isotopes', \
        fs                  u 1:10 w lp pt 6 ps 0.6 lw 2 dt 2 lc rgb '#2171b5' t 'RTA + Wigner, '.wi, \
        'kappa_summary.dat' u 1:(wf2 ? $14 : 1/0) w lp pt 5 ps 0.6 lw 2 lc rgb '#e6550d' t (wf2 ? 'full + Wigner, no isotopes' : ''), \
        fs                  u 1:(wf2 ? $14 : 1/0) w lp pt 4 ps 0.6 lw 2 dt 2 lc rgb '#e6550d' t (wf2 ? 'full + Wigner, '.wi : '')
   unset logscale y
}

set output 'kappa_wigner_modes-NAME.pdf'
set title 'NAME: Wigner kappa summed over the lowest bands'
set style fill solid 0.85 noborder
plot 'kappa_wigner_modes.dat' u 1:14 w filledcurves x1 lc rgb '#c6dbef' t 'all bands (total)', \
     ''                       u 1:10 w filledcurves x1 lc rgb '#6baed6' t 'TA1 + TA2 + LA', \
     ''                       u 1:6  w filledcurves x1 lc rgb '#2171b5' t 'TA1 + TA2', \
     ''                       u 1:2  w filledcurves x1 lc rgb '#08306b' t 'TA1', \
     ''                       u 1:14 w l lw 1.5 lc rgb 'black' notitle
set style fill empty

# one PDF per temperature; the temperature is the part of the file name between '_T' and '.dat'
tlabel(f) = substr(f, strstrt(f, '_T') + 2, strlen(f) - 4)
set logscale x
set format x '10^{%T}'
set xlabel 'mean free path (nanometres)'
fm = system('ls kappa_cumul_mfp_T*.dat 2>/dev/null')
do for [f in fm] {
   t = tlabel(f)
   set output 'kappa_cumul_mfp_T'.t.'-NAME.pdf'
   set title 'NAME: cumulative kappa versus mean free path, T = '.t.' K'
   set key top left
   # from 0.1 nm (user, 2026-11-23): a mean free path below an interatomic distance is meaningless; the curves start
   # at the kappa of the modes with mfp < 0.1 nm (cumulative, so they are included, not dropped)
   set xrange [0.1:*]
   wf = (ncol(f) >= 20)
   plot f u ($1 >= 0.1 ? $1 : 1/0):2   w l lw 2 t 'RTA', \
        f u ($6 >= 0.1 ? $6 : 1/0):7   w l lw 2 t 'full solution (tau_{eff})', \
        f u ($11 >= 0.1 ? $11 : 1/0):12 w l lw 2 t 'Wigner (P + C)', \
        f u (wf && $16 >= 0.1 ? $16 : 1/0):(wf ? $17 : 1/0) w l lw 2 dt 2 t (wf ? 'Wigner full (full + C)' : '')
}
set autoscale x
unset logscale x
set format x '% h'
set xlabel 'frequency (1/cm)'
ff = system('ls kappa_cumul_freq_T*.dat 2>/dev/null')
do for [f in ff] {
   t = tlabel(f)
   set output 'kappa_cumul_freq_T'.t.'-NAME.pdf'
   set title 'NAME: cumulative kappa versus frequency, T = '.t.' K'
   set key bottom right
   wf = (ncol(f) >= 18)
   plot f u 1:3  w l lw 2 t 'RTA', \
        f u 1:7  w l lw 2 t 'full solution', \
        f u 1:11 w l lw 2 t 'Wigner (P + C)', \
        f u 1:(wf ? $15 : 1/0) w l lw 2 dt 2 t (wf ? 'Wigner full (full + C)' : '')
}

# scattering rates (user, 2026-12-09): 1/tau in 1/ps versus frequency at every IBZ point and mode, one file per T:
# normal (1/tau_N), umklapp (1/tau_U), total (1/tau, the RTA linewidth Gamma = 2 Im Sigma in angular units), and the
# elastic part (isotopes, point defects, FC2 disorder, boundary) = total - N - U when it is there. Modes below 1 1/cm (the
# acoustic modes at Gamma) are left out. Normal / umklapp: Peierls' definition with q1, q2, q3 in the first
# Brillouin zone (THERMACOND/umklapp.f90). A zero rate is written as tau = 1e30 s (e.g. the umklapp rate of a mode at
# Gamma, where every process is normal) and is not drawn; the axis starts 4 decades below the smallest total rate.
if (ncol('tau_RTA.dat') >= 11) {
   set logscale y
   set format y '10^{%T}'
   set xlabel 'frequency (1/cm)'
   set ylabel 'scattering rate 1/tau (1/ps)'
   set key bottom right samplen 1
   tlist = system("awk '!/^ *#/ && NF>10 {print $1}' tau_RTA.dat | sort -gu")
   el = 1e-12                                    # 1/s -> 1/ps
   do for [ts in tlist] {
      tt = ts + 0.
      t = (abs(tt - int(tt + 0.5)) < 1e-6) ? sprintf('%d', int(tt + 0.5)) : sprintf('%.1f', tt)
      set output 'scattering_rates_T'.t.'-NAME.pdf'
      set title 'NAME: phonon scattering rates, T = '.t.' K'
      nel = int(system("awk -v t=".ts." '!/^ *#/ && NF>10 && ($1-t)^2<1e-6 && $7>1 && (1/$11-1/$9-1/$10)*$11 > 2e-3 {n++} END {print n+0}' tau_RTA.dat"))
      ymin = system("awk -v t=".ts." '!/^ *#/ && NF>10 && ($1-t)^2<1e-6 && $7>1 && $11>0 {r=1e-12/$11; if (m==0 || r<m) m=r} END {print m+0}' tau_RTA.dat") + 0.
      if (ymin > 0) { set yrange [ymin*1e-4:*] } else { set yrange [*:*] }   # 4 decades below the smallest total rate; smaller N, U rates are off scale
      # the elastic part only where it is above 2e-3 of the total: tau_RTA.dat has 5 figures, so below that it is print rounding
      plot 'tau_RTA.dat' u (abs($1-tt) < 1e-3 && $7 > 1 ? $7 : 1/0):(el/$11) w p pt 7 ps 0.6 lc rgb 'black' t 'total', \
           ''            u (abs($1-tt) < 1e-3 && $7 > 1 && $9  < 1e20 ? $7 : 1/0):(el/$9)  w p pt 6 ps 0.6 lc rgb '#2171b5' t 'normal', \
           ''            u (abs($1-tt) < 1e-3 && $7 > 1 && $10 < 1e20 ? $7 : 1/0):(el/$10) w p pt 4 ps 0.6 lc rgb '#e6550d' t 'umklapp', \
           ''            u (abs($1-tt) < 1e-3 && $7 > 1 && (1/$11-1/$9-1/$10) > 2e-3/$11 ? $7 : 1/0):(el*(1/$11-1/$9-1/$10)) \
                           w p pt 8 ps 0.6 lc rgb '#31a354' t (nel > 0 ? 'elastic (isotopes, defects, boundary)' : '')
   }
   set yrange [*:*]
   unset logscale y
   set format y '% h'
}
unset output
