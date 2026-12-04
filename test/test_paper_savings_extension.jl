using Test
using .NumericsResults

@testset "Savings table adds paired N3 time and the complete support row" begin
    NR=NumericsResults
    ratios=Dict{String,Any}[];mechanisms=Dict{String,Any}[]
    for (i,group) in enumerate(NR.PAPER_GROUPS),rule in ("fixed","spectral")
        spectral=rule=="spectral"
        for (ours,other,metric,value) in (
                ("explicit_n3_$rule","objective_n3_$rule","g_evals",i+(spectral ? 10.346 : .234)),
                ("explicit_n3_$rule","objective_n3_$rule","primary_seconds",i+(spectral ? 70.912 : 60.891)),
                ("explicit_n0_$rule","parameter_$rule","model_solves",i+(spectral ? 30.567 : 20.456)),
                ("explicit_n0_$rule","parameter_$rule","primary_seconds",i+(spectral ? 50.789 : 40.678)))
            row=Dict("group"=>group,"ours"=>ours,"competitor"=>other,"metric"=>metric,
                "geomean"=>value,"median"=>9999.0,"n_used"=>7,"excluded"=>2)
            push!(ratios,row,merge(row,Dict("ours"=>"explicit_n1_$rule","geomean"=>9999.0)))
        end
        for setting in ("explicit_n3_$rule","objective_n3_$rule")
            push!(mechanisms,Dict("group"=>group,"beta_rule"=>rule,"setting"=>setting,
                "ours"=>"explicit_n3_$rule","competitor"=>"objective_n3_$rule",
                "rejected_g_total"=>startswith(setting,"objective") ?
                    (spectral ? 13926+i : 1199647+i) : 9999))
        end
    end
    support_savings=Dict{String,Any}[]
    for rule in ("fixed","spectral"), (ours,other,metric,value) in (
            ("explicit_n3_$rule","objective_n3_$rule","g_evals",9999.0),
            ("explicit_n3_$rule","objective_n3_$rule","primary_seconds",9999.0),
            ("explicit_n0_$rule","parameter_$rule","model_solves",rule=="fixed" ? 8.216 : 9.127),
            ("explicit_n0_$rule","parameter_$rule","primary_seconds",rule=="fixed" ? 4.378 : 5.489))
        push!(support_savings,Dict("group"=>"P2 support function","ours"=>ours,
            "competitor"=>other,"metric"=>metric,"geomean"=>value,"median"=>9999.0))
    end
    support=[Dict("beta_rule"=>rule,"eligible"=>120,
        "g_ratio"=>Dict{String,Any}("geomean"=>g,"median"=>9999.0),
        "time_ratio"=>Dict{String,Any}("geomean"=>time,"median"=>9999.0))
        for (rule,g,time) in (("fixed",3.194,2.444),("spectral",1.344,1.154))]
    for (rule,rejected) in (("fixed",234567),("spectral",12345)),
            setting in ("explicit_n3_$rule","objective_n3_$rule")
        push!(mechanisms,Dict("group"=>"P2 support function","beta_rule"=>rule,"setting"=>setting,
            "ours"=>"explicit_n3_$rule","competitor"=>"objective_n3_$rule",
            "rejected_g_total"=>startswith(setting,"objective") ? rejected : 9999))
    end
    render(items=ratios,totals=mechanisms;kwargs...)=
        sprint(io->NR._paper_savings_table(io,reverse(items),reverse(totals);kwargs...))
    supports_keywords=hasmethod(NR._paper_savings_table,
        Tuple{IOBuffer,typeof(ratios),typeof(mechanisms)},(:support,:support_savings))
    @test supports_keywords
    if supports_keywords
        tex=render(;support=reverse(support),support_savings=reverse(support_savings))
        function cells(label,body=tex)
            matches=filter(line->startswith(line,label*" & "),split(body,'\n'))
            @test length(matches)==1
            isempty(matches) && return String[]
            split(replace(only(matches),r"\s*\\\\\s*$"=>"")," & ")
        end

        @test occursin(raw"\multicolumn{6}{c}{Full-objective acceptance, (N3)}",tex)
        @test occursin(raw"\multicolumn{4}{c}{Re-solve, (N0)}",tex)
        @test occursin(raw"\cmidrule(lr){2-7}\cmidrule(l){8-11}",tex)
        @test occursin(raw"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(l){10-11}",tex)
        @test !occursin("9999",tex)
        @test length(findall(raw"\begin{tabular}",tex))==1
        @test count(line->occursin(raw"$\beta=1$",line),split(tex,'\n'))==1
        for (i,label) in enumerate(("1","2",raw"2 ($C^1$)","3","4 (local)"))
            row=cells(label)
            @test length(row)==11
            length(row)==11 || continue
            # The eight existing cells keep their original pair, metric and beta rule.
            @test row[[2,3,4,5,8,9,10,11]]==[
                "$(i).23","$(i+10).35","1{,}199{,}$(647+i)","13{,}$(926+i)",
                "$(i+20).46","$(i+30).57","$(i+40).68","$(i+50).79"]
            @test row[6:7]==["$(i+60).89","$(i+70).91"]
        end
        @test cells("2 (support)")==["2 (support)","3.19","1.34","234{,}567","12{,}345",
            "2.44","1.15","8.22","9.13","4.38","5.49"]

        partial=render(Dict{String,Any}[],Dict{String,Any}[])
        @test cells("2 (support)",partial)==["2 (support)";fill("--",10)]
        @test cells("4 (local)",partial)==["4 (local)";fill("--",10)]

        # A missing statistic remains unavailable rather than borrowing another rule.
        unavailable=deepcopy(support);unavailable[1]["time_ratio"]["geomean"]=nothing
        @test cells("2 (support)",render(;support=unavailable,support_savings))[6:7]==["--","1.15"]
    end
end
