reset
load '../sch.inp'

set pm3d map
set term gif animate delay 5 optimize
set out 'real8.gif'
set xrange [-39:39]
set yrange [-30:30]
set zrange [:0.0002]
set cbrange [:0.0002]

N_end = int(N_step * m / (q * Bz) * 105 / 100)

do for [i = 0 : N_end : N_rec_rho] {
    fname = sprintf("../OUT/%08d.rho", i)
    set title sprintf("Step = %d", i)
    splot fname using 1:2:3 notitle
}

set out
