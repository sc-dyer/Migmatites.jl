@testitem "Melting path tests" begin
    using JPerpleX
    using DataFrames
    sourcelib = init_meemum("23SD20A_melt-test1/MeltSource")
    source_compo = getcompo(sourcelib)
    t_path = [600,1100]
    p_path = [10000,10000]

    melts, restite_compos, system_steps, extract_T, extract_P = opensystem_melting_path(sourcelib, source_compo,t_path,p_path)
    h2ostart = 0.001
    
    
    # source_compo = change_list_component(source_compo,h2ostart,"H2O")
    # t_path2 = [800,800]
    # x_range = [h2ostart,0.2]
    
    # melts, restite_compos, system_steps, extract_T, extract_X = opensystem_melting_path(sourcelib, source_compo,t_path2,x_range,10000,numsteps=1000)
    # @show melts
    # @show extract_X

    close_meemum!(sourcelib)
    
    
    sourcefile = "23SD20A_melt-test4/MeltSource"
    hostfile = "23SD20A_melt-test4/Host"
    #TODO: add proper tests for this
    melts_f, hosts, restite_compos, system_steps, extract_T, extract_P = melt_cycle_model_open(hostfile,sourcefile,800,9000,t_path,p_path,numsteps = 1000)
    @test length(melts_f) > 1


    sourcefile = "23SD20A_melt-test3/MeltSource"
    hostfile = "23SD20A_melt-test3/Host"
    
    melts_f, hosts, restite_compos, system_steps, extract_T, extract_P = melt_cycle_model_closed(hostfile,sourcefile,800,9000,t_path,p_path,0.1,numsteps = 1000)
    @test length(melts_f) > 1
end