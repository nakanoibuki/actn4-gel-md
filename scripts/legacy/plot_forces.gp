set terminal png
set output "forces.png"
set datafile separator "\t"
set key autotitle columnhead
set xlabel "k_{theta}"
set ylabel "Force"
set title "Forces from force.csv"
plot "force.csv" using 1:2 with lp, \
     "" using 1:3 with lp, \
     "" using 1:4 with lp, \
     "" using 1:5 with lp, \
     "" using 1:6 with lp, \
     "" using 1:7 with lp
