# Pure LaTeX bodies. Captions, notes and table numbering belong to the manuscript.
function _paper_tex_escape(value)
    replacements=Dict('&'=>raw"\&",'%'=>raw"\%",'$'=>raw"\$",'#'=>raw"\#",'_'=>raw"\_",
        '{'=>raw"\{",'}'=>raw"\}",'~'=>raw"\textasciitilde{}",'^'=>raw"\textasciicircum{}",
        '\\'=>raw"\textbackslash{}")
    join(get(replacements,c,string(c)) for c in string(value))
end

function _paper_text(value)
    text=_paper_tex_escape(value)
    replace(text,"C¹"=>raw"$C^1$","β"=>raw"$\beta$","beta-one"=>raw"$\beta=1$",
        r"\bg\b"=>raw"$g$",r"\bf\b"=>raw"$f$")
end

_paper_num(x)=isnothing(x) ? "--" : @sprintf("%.4g",x)
_paper_total(x)=isnothing(x) ? "--" : string(x)
_paper_decimal(x;digits=2)=isnothing(x) ? "--" : @sprintf("%.*f",digits,x)
_paper_count(x)=isnothing(x) ? "--" : replace(string(BigInt(x)),r"(?<=\d)(?=(?:\d{3})+$)"=>"{,}")
_paper_metric_tex(metric)=_paper_text(PAPER_METRIC_LABELS[metric])

function _paper_rate_cell(success,eligible)
    eligible==0 && return "--"
    "$success/$eligible ("*@sprintf("%.1f",100success/eligible)*raw"\%)"
end

function _paper_tabular(io,headers,rows;columns="l"^length(headers),group=nothing,
        group_headers=nothing,cmidrules=nothing)
    println(io,raw"\begin{tabular}{@{}",columns,raw"@{}}")
    println(io,raw"\toprule")
    if !isnothing(group)
        println(io,raw"\multicolumn{",length(headers),raw"}{l}{",group,"} ", '\\','\\')
    end
    if !isnothing(group_headers)
        println(io,join(group_headers," & "),' ', '\\','\\')
        !isnothing(cmidrules) && println(io,cmidrules)
    end
    println(io,join(headers," & "),' ', '\\','\\')
    println(io,raw"\midrule")
    for row in rows
        length(row)==length(headers) || throw(ArgumentError("table row has the wrong number of cells"))
        println(io,join(string.(row)," & "),' ', '\\','\\')
    end
    println(io,raw"\bottomrule")
    println(io,raw"\end{tabular}")
    println(io)
end

function _paper_success_table(io,outcomes)
    lookup=Dict((r["group"],r["setting"])=>r for r in outcomes)
    rows=Vector{Any}[]
    for setting in PAPER_ALL_SETTINGS
        cells=Any[paper_tex_label(setting)]
        for group in PAPER_GROUPS
            item=get(lookup,(group,setting),nothing)
            cell=setting in _paper_settings(group) ? "Pending" : "N/A"
            if !isnothing(item)
                cell=item["eligible"]==0 ? "--" : string(item["success"],"/",item["eligible"])
                item["missing"]>0 && (cell*=raw"$^{*}$")
            end
            push!(cells,cell)
        end
        push!(rows,cells)
    end
    headers=["Method","1","2",raw"2 ($C^1$)","3","4 (local)"]
    _paper_tabular(io,headers,rows;columns=raw"l*{5}{r}",
        group_headers=["",raw"\multicolumn{5}{c}{Problem}"],cmidrules=raw"\cmidrule(l){2-6}")
end

function _paper_savings_table(io,items,mechanisms;
        support=Dict{String,Any}[],support_savings=Dict{String,Any}[])
    ratios=Dict((r["group"],r["competitor"],r["ours"],r["metric"])=>r for r in [items;support_savings])
    totals=Dict((r["group"],r["beta_rule"],r["setting"],r["ours"],r["competitor"])=>r for r in mechanisms)
    support_by_rule=Dict(r["beta_rule"]=>r for r in support)
    function ratio_cell(group,other,ours,metric)
        if group=="P2 support function" && startswith(other,"objective_n3_")
            row=get(support_by_rule,last(split(ours,'_')),nothing)
            if !isnothing(row)
                key=metric=="g_evals" ? "g_ratio" : "time_ratio"
                return _paper_decimal(row[key]["geomean"])
            end
        end
        row=get(ratios,(group,other,ours,metric),nothing)
        _paper_decimal(isnothing(row) ? nothing : row["geomean"])
    end
    function rejected_cell(group,rule)
        ours="explicit_n3_$rule";other="objective_n3_$rule"
        row=get(totals,(group,rule,other,ours,other),nothing)
        _paper_count(isnothing(row) ? nothing : row["rejected_g_total"])
    end
    function savings_row(group)
        label=group=="P2 support function" ? "2 (support)" :
            replace(paper_group_label(group;tex=true),"Problem "=>""," variant"=>"")
        Any[label,
            [ratio_cell(group,"objective_n3_$rule","explicit_n3_$rule","g_evals")
                for rule in ("fixed","spectral")]...,
            [rejected_cell(group,rule) for rule in ("fixed","spectral")]...,
            [ratio_cell(group,"objective_n3_$rule","explicit_n3_$rule","primary_seconds")
                for rule in ("fixed","spectral")]...,
            [ratio_cell(group,"parameter_$rule","explicit_n0_$rule",metric)
                for metric in ("model_solves","primary_seconds") for rule in ("fixed","spectral")]...]
    end
    emit_row(cells)=println(io,join(cells," & "),' ','\\','\\')
    println(io,raw"\begin{tabular}{@{}l*{10}{r}@{}}")
    println(io,raw"\toprule")
    emit_row(["",raw"\multicolumn{6}{c}{Full-objective acceptance, (N3)}",
        raw"\multicolumn{4}{c}{Re-solve, (N0)}"])
    println(io,raw"\cmidrule(lr){2-7}\cmidrule(l){8-11}")
    emit_row(["",raw"\multicolumn{2}{c}{$g$ evaluations}",
        raw"\multicolumn{2}{c}{$g$ at rejected trials}",raw"\multicolumn{2}{c}{Time}",
        raw"\multicolumn{2}{c}{Model solves}",raw"\multicolumn{2}{c}{Time}"])
    println(io,raw"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(l){10-11}")
    emit_row(["Problem";repeat([raw"$\beta=1$","spectral"],5)])
    println(io,raw"\midrule")
    for group in PAPER_GROUPS
        emit_row(savings_row(group))
        group=="P2" && emit_row(savings_row("P2 support function"))
    end
    println(io,raw"\bottomrule")
    println(io,raw"\end{tabular}")
    println(io)
end

function _paper_initial_table(io,initializations)
    pooled=Dict((r["setting"],r["initialization"])=>r for r in initializations if r["block"]=="all")
    rows=Vector{Any}[]
    for setting in PAPER_G_SETTINGS
        label=replace(paper_tex_label(setting),"Algorithm 1, "=>"")
        cells=Any[label]
        for init in ("G0","G1","G2")
            row=get(pooled,(setting,init),nothing)
            push!(cells,_paper_count(isnothing(row) ? nothing : row["success"]))
        end
        for metric in ("g_evals","primary_seconds"),init in ("G1","G2")
            row=get(pooled,(setting,init),nothing)
            push!(cells,_paper_decimal(isnothing(row) ? nothing : row["ratios"][metric]["geomean"]))
        end
        push!(rows,cells)
    end
    _paper_tabular(io,["Algorithm 1","(G0)","(G1)","(G2)","(G1)/(G0)","(G2)/(G0)",
            "(G1)/(G0)","(G2)/(G0)"],rows;columns=raw"l*{7}{r}",
        group_headers=["",raw"\multicolumn{3}{c}{Successful runs}",
            raw"\multicolumn{2}{c}{$g$ evaluations}",raw"\multicolumn{2}{c}{Time}"],
        cmidrules=raw"\cmidrule(lr){2-4}\cmidrule(lr){5-6}\cmidrule(l){7-8}")
end

function _paper_front_table(io,fronts)
    rows=[Any[paper_tex_label(setting),
        [_paper_decimal(fronts[block]["settings"][setting][metric];
            digits=block=="fds" && metric=="hypervolume" ? 1 : 2)
            for block in ("fds","sd") for metric in ("purity","gamma","delta","hypervolume")]...]
        for setting in [PAPER_SETTINGS;"scalarization"]]
    _paper_tabular(io,["Method";repeat(["Purity",raw"$\Gamma$",raw"$\Delta$","Hypervolume"],2)],rows;
        columns=raw"l*{8}{r}",
        group_headers=["",raw"\multicolumn{4}{c}{FDS}",raw"\multicolumn{4}{c}{SD}"],
        cmidrules=raw"\cmidrule(lr){2-5}\cmidrule(l){6-9}")
end
