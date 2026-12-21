@testitem "Partitioning tests" begin
    using JPerpleX
    using DataFrames

    function feldspar_conditions(phase)
        if lowercase(phase.name) == "fsp"
            k2o = getchemical(phase.composition,"K2O")
            na2o = getchemical(phase.composition,"Na2O")
            cao = getchemical(phase.composition,"CaO")
        
            if mol(k2o*2) >0.1
                return changename(phase,"Afs")
            else
                return changename(phase,"Pl")
            end
        else
            return phase
        end
    end

    testdf, xvar, yvar = read_werami_output("20SD06_R2c_1_trimmed.phm",iscelsius=true,iskbar = true)
    
    petrodf = werami_to_petrosys(testdf, xvar, yvar,phasefunc =[feldspar_conditions])
    kd_vals = import_Kd_values("zr_kd.csv")
    add_te!.(petrodf[!,:system],(TraceElement("Zr",91.224,1001),))
    calc_Zr!.(petrodf[!,:system],petrodf[!,xvar],(kd_vals,))
    petrodf[!,"Zircon (mass frac)"] = calc_zircon!.(petrodf[!,:system])
    petrorows = eachrow(petrodf)

    @show petrorows[126]
    
    testitem = petrorows[126][:system]
    melt = getmelt(testitem)
    meltcompo = melt.composition
    na = mol(getchemical(meltcompo,"Na2O"))*2
    k = mol(getchemical(meltcompo,"K2O"))*2
    ca = mol(getchemical(meltcompo,"CaO"))
    al = mol(getchemical(meltcompo,"Al2O3"))*2
    si = mol(getchemical(meltcompo,"SiO2"))
    
    @show massfrac(melt,testitem)
    @show zircon_saturation(getmelt(testitem),799)
    zirconweight = petrorows[126]["Zircon (mass frac)"]
    @test round(concentration(getchemical(getphase(testitem,"melt")[1],"Zr")),sigdigits=3) ≈ 205
    @test round(concentration(getchemical(getphase(testitem,"Cpx")[1],"Zr")),sigdigits=3) ≈ 25.6
    @test round(concentration(getchemical(getphase(testitem,"Ilm")[1],"Zr")),sigdigits=3) ≈ 472
    @test round(concentration(getchemical(getphase(testitem,"Sp")[1],"Zr")),sigdigits=3) ≈ 24.6
    @test round(zirconweight,sigdigits=3) ≈ 0.00198
end