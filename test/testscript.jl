using JPerpleX
using DataFrames
using Migmatites

t_path = [600,1100]
p_path = [10000,10000]

sourcefile = "23SD20A_melt-test3/MeltSource"
hostfile = "23SD20A_melt-test3/Host"
sourcelib = init_meemum(sourcefile)
close_meemum!(sourcelib)   

# @test length(melts_f) > 1
melts_f, hosts, restite_compos, system_steps, extract_T, extract_P = melt_cycle_model_closed(hostfile,sourcefile,800,9000,t_path,p_path,0.1,numsteps = 1000)
