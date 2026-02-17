set terminal jpeg size 1400,1000 enhanced font 'Arial,11'
set output 'graph.png'
set key outside right
set xlabel 'time'
set ylabel 'x'
set autoscale xy

set multiplot layout 2,2 

set title "t=1e-1"
plot"result1.txt" w l

set title "t=1e-2"
plot"result2.txt" w l

set title "t=1e-3"
plot"result3.txt" w l 

set title "t=1e-4"
plot"result4.txt" w l

unset multiplot
set output
