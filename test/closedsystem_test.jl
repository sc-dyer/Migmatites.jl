@testitem "Closed system tests" begin
    using JPerpleX
    using DataFrames
    using CairoMakie
    
    #TODO: modify these tests when I change equilibrate_closed_system
    hostlib = init_meemum("23SD20A_melt-test3/Host")
    hostcompo = hostlib.composition
    close_meemum!(hostlib)

    sourcelib = init_meemum("23SD20A_melt-test3/MeltSource")
    sourcecompo = sourcelib.composition
    

    compo1, compo2 = balance_component(sourcecompo,hostcompo,"H2O",0.01,2.0)

    @test round(molfrac(compo1,"H2O"),sigdigits = 3) ≈ 0.161 
    @test round(molfrac(compo2,"H2O"),sigdigits = 3) ≈ 0.0206

    source, melt, host = equilibrate_closed_system(sourcelib,sourcecompo,hostcompo,875,10000,800,9000,2.0)
    
    sourcemelt = getmelt(source)
    sourcemelth2o= getchemical(sourcemelt.composition,"H2O")
    @test round(sourcemelth2o.mol,digits=5) ≈ 0.46122
    @test round(sourcemelt.vol/source.vol * 100,digits=2) ≈ 96.65
    # @test sourcemelt.composition .≈ melt.composition
    
    melth2o = getchemical(melt.composition,"H2O")
    @test round(melth2o.μ,sigdigits=6) ≈ -316142
    @test round(melth2o.mol,digits=3) ≈ 45.111
    
    hosth2o = getchemical(host.composition,"H2O")

    @test round(hosth2o.mol,digits=3) ≈ 0.87
    @test round(hosth2o.μ,sigdigits = 6) ≈ -316143
    hostmelt = getmelt(host)
    @test round(hostmelt.vol/host.vol*100,digits=2) ≈ 2.24

    h2ostart = 1.0
    h2oend = 50.0
    
    source_compo1 = change_list_component(sourcecompo,h2ostart,"H2O")
    source_compo2 = change_list_component(sourcecompo,h2oend,"H2O")

    sourcecomporange = range(source_compo1,source_compo2,10)
    # sources = PetroSystem[]
    # melts = PetroSystem[]
    # hosts = PetroSystem[]
    # for i in 1:lastindex(sourcecomporange)
    #     sourcei, melti, hosti = equilibrate_closed_system(sourcelib,sourcecomporange[i],hostcompo,875,10000,800.9000,2.0)
    # end
    systems = equilibrate_closed_system.((sourcelib,),sourcecomporange,(hostcompo,),875,10000,800,9000,2.0)
    # for i in 1:lastindex(systems)
    #     @show molfrac(getcompo(systems[i][2]),"H2O")
    #     @show molfrac(getcompo(systems[i][3]),"H2O")
    # end
    source = systems[10][1]
    melt = systems[10][2]
    host = systems[10][3]
    sourcemelt = getmelt(source)
    sourcemelth2o= getchemical(sourcemelt.composition,"H2O")
    @test round(sourcemelth2o.mol,digits=5) ≈ 0.67574
    @test round(sourcemelt.vol/source.vol * 100,digits=2) ≈ 97.78
    # @test sourcemelt.composition .≈ melt.composition

    melth2o = getchemical(melt.composition,"H2O")
    @test round(melth2o.μ,sigdigits=6) ≈ -314457
    @test round(melth2o.mol,digits=3) ≈ 39.122
    
    hosth2o = getchemical(host.composition,"H2O")

    @test round(hosth2o.mol,digits=3) ≈ 28.919
    @test round(hosth2o.μ,sigdigits=6) ≈ -314458
    hostmelt = getmelt(host)
    @test round(hostmelt.vol/host.vol*100,digits=2) ≈ 95.26
    hostmelth2o = getchemical(hostmelt.composition,"H2O")
    @test round(hostmelth2o.mol,digits=2) ≈ 0.55

    hosts = [sys[3] for sys in systems]
    fig = Figure(size = (600,450))
    ax = Axis(fig[1,1])
    modebox!(ax,range(h2ostart,h2oend,10),hosts)
    fig[1,2] = Legend(fig,ax)
    save("23SD20A_melt-test3/Host.svg",fig)

    # equilibrate_melt_closedsys


    close_meemum!(sourcelib)   
end
