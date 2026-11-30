reset
load '../sch.inp'

set pm3d map
set term gif animate delay 5 optimize
set out 'real8_j.gif'
set xrange [-26:26]
set yrange [-20:20]
set zrange [0:0.0002]
set cbrange [0:0.0002]

N_end = int(N_step * m / (q * Bz) * 105 / 100)

do for [i = 0 : N_end : N_rec_rho] {
    fname = sprintf("../OUT/%08d.rho", i)
    set title sprintf("Step = %d", i)
    splot fname using 1:2:5 notitle
}

set out

