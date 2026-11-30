reset
set pm3d map
set term gif animate
set out 'real8.gif'
set xrange [-39:39]
set yrange [-30:30]
set zrange [:0.0002]
#set cbrange [:2e-32]
splot '../OUT/00000000.rho' us 1:2:3
set out

