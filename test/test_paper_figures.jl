using Test

@testset "Figure styles, axes and analytic annotations preserve input data" begin
    if get(ENV,"PROXGRAD_TEST_REPORT_PLOTS","0")=="1"
        NR=NumericsResults
        if !isdefined(NR,:_paper_profiles_figure)
            pushfirst!(LOAD_PATH,joinpath(@__DIR__,"..","analysis","report"))
            Base.include(NR,joinpath(@__DIR__,"..","analysis","paper_plots.jl"))
        end
        call(name,args...;kwargs...)=Base.invokelatest(getfield(NR,name),args...;kwargs...)
        settings=NR._paper_comparison_settings(NR.PAPER_ALL_SETTINGS)
        for family in (["lipschitz","regularization","bento_subgradient"],
                ["cg_armijo","cg_nonmonotone"],
                ["tanabe_armijo","bello_explicit","chen_average","peng_max","peng_average","zhao_gumo"])
            styles=[call(:_paper_comparison_style,s) for s in family]
            @test length(unique(s.color for s in styles))==1
            @test all(s->hasproperty(s,:marker),styles)
            if all(s->hasproperty(s,:marker),styles)
                @test length(unique(s.marker for s in styles))==length(family)
            end
        end
        explicit=[call(:_paper_style,s) for s in NR.PAPER_OURS]
        @test length(unique(s.color for s in explicit))==2
        @test all(s->s.linestyle==:solid,explicit)
        @test call(:_paper_style,"explicit_n3_fixed").color==call(:_paper_comparison_style,"explicit_n3_fixed").color

        mktempdir() do dir
            profiles=[Dict{String,Any}("group"=>"P1","metric"=>metric,"settings"=>settings,
                "input_count"=>4,"ratios"=>Dict(s=>[1.,2.,4.,8.] for s in settings)) for metric in NR.PAPER_PROFILE_COSTS]
            original=deepcopy(profiles)
            meta=call(:_paper_profiles_figure,joinpath(dir,"comparison.pdf"),profiles,settings)
            @test profiles==original
            @test meta["tick_font_pt"]==meta["axis_font_pt"]
            @test meta["axis_labels"]==["",""]
            @test meta["metric_headings"]["primary_seconds"]=="time"
            @test length(meta["legend_families"])==4
            positions=meta["marker_positions"]["P1"]["primary_seconds"]
            @test all(s->length(positions[s])==5,settings)
            @test length(unique(Tuple(positions[s]) for s in settings))==length(settings)

            variants=[merge(p,Dict("settings"=>NR.PAPER_OURS,"ratios"=>Dict(s=>[1.,2.,4.,8.] for s in NR.PAPER_OURS))) for p in profiles]
            meta=call(:_paper_profiles_figure,joinpath(dir,"variants.pdf"),variants,NR.PAPER_OURS;variants=true)
            @test meta["legend_layout"]=="control-by-beta table"
            @test meta["legend_rows"]==["N0","N1","N2","N3"]
            @test meta["legend_columns"]==["fixed","spectral"]

            curves=[Dict("block"=>block,"k"=>collect(0:24),"common_upper"=>1. ./collect(1:25),
                "direction_norm_upper"=>1. ./sqrt.(collect(1:25))) for block in ("main","c1")]
            original=deepcopy(curves)
            meta=call(:_paper_rates_figure,joinpath(dir,"rates.pdf"),curves)
            @test curves==original
            @test meta["row_titles"]==["Problem 2","Problem 2 (C¹ variant)"]
            @test meta["reference_legend_count"]==0
            @test all(p->all(isinteger,p["x_ticks"]) && all(isinteger,p["y_tick_exponents"]),meta["panels"])
            @test all(p->all(t->t in p["x_ticks"],[1,2,5,10,20]),meta["panels"])

            paths=[Dict{String,Any}("selection"=>side,"control"=>"N$k","iterations"=>2,
                "rejected_trials"=>1,"raw_path_identity"=>side,"status"=>"success",
                "disk_points"=>[[0.,0.],[.4,s],[tanh(.5),s/8]])
                for (side,s) in (("negative",-.1),("positive",.1)) for k in 0:3]
            original=deepcopy(paths)
            meta=call(:_paper_paths_figure,joinpath(dir,"paths.pdf"),paths)
            @test paths==original
            lower=meta["initial_model_minimizers"]["negative"]
            upper=meta["initial_model_minimizers"]["positive"]
            @test lower[1]==upper[1] && lower[2]==-upper[2] && lower[2]<0
            r=2atanh(hypot(lower...))
            @test abs(coth(r)/r-inv(sinh(r)^2)-inv(3tanh(1.)))<1e-12
            @test 2lower[1]/(1+sum(abs2,lower))≈tanh(1.)
            @test meta["anchors"]==[[tanh(1.5),0.],[tanh(1.),0.]]
            @test meta["path_legend_labels"]==[raw"First direction $v^-$",raw"First direction $v^+$"]
            @test meta["limits"][1]>-1 && meta["limits"][2]<1

            shown=["explicit_n3_spectral","chen_average","lipschitz","cg_armijo","cg_nonmonotone","scalarization"]
            front=Dict("sd"=>Dict("settings"=>Dict(s=>Dict("points"=>[[0.,4.],[2.,1.]]) for s in shown)))
            reference=Dict("points"=>[[0.,4.],[1.,2.],[2.,1.]])
            original=deepcopy((front,reference))
            meta=call(:_paper_front_figure,joinpath(dir,"fronts.pdf"),front;reference_front=reference)
            @test (front,reference)==original
            @test meta["panel_settings"]==shown
            @test meta["rows"]==2 && meta["columns"]==3
            @test meta["reference_points"]==3 && meta["inset_count"]==0
            @test all(==(meta["limits"]),meta["panel_limits"])
            @test all(==(2),values(meta["merged_points_by_setting"]))
            for name in ("comparison","variants","rates","paths","fronts")
                @test filesize(joinpath(dir,name*".pdf"))>1000
            end
            retained=get(ENV,"PROXGRAD_TEST_FIGURE_OUTPUT","")
            isempty(retained) || (mkpath(dirname(retained));cp(dir,retained))
        end
    end
end
