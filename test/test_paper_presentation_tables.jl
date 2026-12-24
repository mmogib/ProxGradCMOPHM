using Test
using .NumericsResults

@testset "Pure paper table bodies" begin
    NR=NumericsResults
    writers=(:_paper_success_table,:_paper_savings_table,:_paper_initial_table,:_paper_front_table)
    @test all(name->isdefined(NR,name),writers)
    if all(name->isdefined(NR,name),writers)
        render(writer,args...)=sprint(io->getfield(NR,writer)(io,args...))
        function body_only(tex)
            @test occursin(raw"\begin{tabular}",tex)
            @test occursin(raw"\toprule",tex)
            @test occursin(raw"\midrule",tex)
            @test occursin(raw"\bottomrule",tex)
            @test !occursin(r"\\(?:paragraph|caption|begin\{longtable\})",tex)
            @test !occursin(r"T[1-9]\\?\.|A1\\?\.|explicit_n|objective_n|primary_seconds|fail_",tex)
            # Every nonempty emitted line belongs to a table or is a TeX comment.
            inside=false
            for line in split(tex,'\n')
                isempty(strip(line)) && continue
                startswith(line,"%") && continue
                startswith(line,raw"\begin{tabular}") && (inside=true)
                @test inside
                if occursin(" & ",line) || startswith(line,raw"\multicolumn")
                    @test endswith(line,string(' ','\\','\\'))
                end
                startswith(line,raw"\end{tabular}") && (inside=false)
            end
            @test !inside
        end

        @testset "Table 3 savings select the exact N3 and N0 pairs" begin
            ratios=Dict{String,Any}[];mechanisms=Dict{String,Any}[]
            for (i,group) in enumerate(NR.PAPER_GROUPS), rule in ("fixed","spectral")
                spectral=rule=="spectral"
                for (ours,other,metric,value) in (
                        ("explicit_n3_$rule","objective_n3_$rule","g_evals",i+(spectral ? 10.346 : 0.234)),
                        ("explicit_n0_$rule","parameter_$rule","model_solves",i+(spectral ? 30.567 : 20.456)),
                        ("explicit_n0_$rule","parameter_$rule","primary_seconds",i+(spectral ? 50.789 : 40.678)))
                    push!(ratios,Dict("group"=>group,"ours"=>ours,"competitor"=>other,"metric"=>metric,
                        "geomean"=>value,"median"=>9999.0,"n_used"=>7,"excluded"=>2))
                    push!(ratios,merge(last(ratios),Dict("ours"=>"explicit_n1_$rule","geomean"=>9999.0)))
                end
                for setting in ("explicit_n3_$rule","objective_n3_$rule")
                    push!(mechanisms,Dict("group"=>group,"beta_rule"=>rule,"setting"=>setting,
                        "ours"=>"explicit_n3_$rule","competitor"=>"objective_n3_$rule",
                        "rejected_g_total"=>startswith(setting,"objective") ?
                            (spectral ? 13926+i : 1199647+i) : 9999,"n_used"=>7,"excluded"=>2))
                end
            end
            tex=render(:_paper_savings_table,reverse(ratios),reverse(mechanisms))
            body_only(tex)
            @test length(findall(raw"\begin{tabular}",tex))==1
            @test occursin(raw"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(l){10-11}",tex)
            @test count(line->occursin(raw"$\beta=1$",line),split(tex,'\n'))==1
            @test !occursin("9999",tex)
            for (i,group) in enumerate(NR.PAPER_GROUPS)
                label=("1","2",raw"2 ($C^1$)","3","4 (local)")[i]
                rows=filter(line->startswith(line,label*" & "),split(tex,'\n'))
                @test length(rows)==1
                if length(rows)==1
                    @test length(split(only(rows)," & "))==11
                    expected=["$(i).23","$(i+10).35","1{,}199{,}$(647+i)","13{,}$(926+i)",
                        "--","--","$(i+20).46","$(i+30).57","$(i+40).68","$(i+50).79"]
                    @test startswith(only(rows),label*" & "*join(expected," & "))
                end
            end
            @test occursin(raw"1 & 1.23 & 11.35 & 1{,}199{,}648 & 13{,}927 & -- & -- & 21.46 & 31.57 & 41.68 & 51.79",tex)
            partial=render(:_paper_savings_table,[first(ratios)],Dict{String,Any}[])
            @test occursin("1 & 1.23 & -- & -- & -- & -- & -- & -- & -- & -- & --",partial)
            @test occursin("4 (local) & -- & -- & -- & -- & -- & -- & -- & -- & -- & --",partial)
        end

        @testset "Supplementary Material Table S2 initialization uses the pooled study only" begin
            rows=Dict{String,Any}[]
            successes=((915,913,903),(888,885,886),(943,914,922),(959,912,955))
            costs=((2.16,1.23,2.21,1.22),(1.99,1.08,2.04,1.06),
                (3.89,1.58,4.08,1.48),(5.22,1.31,5.03,1.26))
            for block in ("all","main","cauchy"), (i,setting) in enumerate(NR.PAPER_G_SETTINGS), (j,init) in enumerate(("G0","G1","G2"))
                pair=init=="G1" ? (costs[i][1],costs[i][3]) : (costs[i][2],costs[i][4])
                ratios=Dict(metric=>Dict("geomean"=>block=="all" ? value : 9999.0,
                    "median"=>7.0,"n_used"=>3,"excluded"=>1) for (metric,value) in
                    (("iterations",9999.0),("g_evals",pair[1]),("primary_seconds",pair[2])))
                push!(rows,Dict("block"=>block,"setting"=>setting,"initialization"=>init,
                    "success"=>block=="all" ? successes[i][j] : 111,"eligible"=>960,"observed"=>960,"ratios"=>ratios))
            end
            tex=render(:_paper_initial_table,reverse(rows))
            body_only(tex)
            @test length(findall(raw"\begin{tabular}",tex))==1
            @test occursin(raw"\cmidrule(lr){2-4}\cmidrule(lr){5-6}\cmidrule(l){7-8}",tex)
            @test !occursin("9999",tex) && !occursin("111",tex)
            @test !occursin("Algorithm 1,",tex)
            @test !occursin("75.0",tex) && !occursin("/960",tex)
            for (label,values) in (
                    (raw"(N0), $\beta=1$","915 & 913 & 903 & 2.16 & 1.23 & 2.21 & 1.22"),
                    (raw"(N3), $\beta=1$","888 & 885 & 886 & 1.99 & 1.08 & 2.04 & 1.06"),
                    ("(N0), spectral","943 & 914 & 922 & 3.89 & 1.58 & 4.08 & 1.48"),
                    ("(N3), spectral","959 & 912 & 955 & 5.22 & 1.31 & 5.03 & 1.26"))
                @test occursin(label*" & "*values,tex)
            end
            @test count(line->startswith(line,"(N"),split(tex,'\n'))==4
            partial=render(:_paper_initial_table,[first(rows)])
            @test occursin(raw"(N0), $\beta=1$ & 915 & -- & -- & -- & -- & -- & --",partial)
        end

        @testset "Front hypervolume accompanies merged metrics" begin
            metrics=Dict(s=>Dict("purity"=>0.751,"gamma"=>18.012,"delta"=>0.274,"hypervolume"=>1234.56)
                for s in [NR.PAPER_SETTINGS;"scalarization"])
            fronts=Dict(b=>Dict("settings"=>deepcopy(metrics)) for b in ("fds","sd"))
            for metricset in values(fronts["sd"]["settings"])
                merge!(metricset,Dict("purity"=>0.999,"gamma"=>1.291,"delta"=>0.457,"hypervolume"=>12.3456))
            end
            tex=render(:_paper_front_table,fronts)
            body_only(tex)
            for label in ("Purity",raw"$\Gamma$",raw"$\Delta$","Hypervolume")
                @test occursin(label,tex)
            end
            @test length(findall(raw"\begin{tabular}",tex))==1
            @test occursin(raw"\multicolumn{4}{c}{FDS} & \multicolumn{4}{c}{SD}",tex)
            @test occursin(raw"\cmidrule(lr){2-5}\cmidrule(l){6-9}",tex)
            for setting in [NR.PAPER_SETTINGS;"scalarization"]
                label=NR.paper_tex_label(setting)
                @test count(line->startswith(line,label*" & "),split(tex,'\n'))==1
                @test occursin(label*" & 0.75 & 18.01 & 0.27 & 1234.6 & 1.00 & 1.29 & 0.46 & 12.35",tex)
            end
        end

    end
end
