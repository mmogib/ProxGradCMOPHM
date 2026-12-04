# Loaded in the pinned reporting environment; pure labels/tables load with NumericsResults.
using CairoMakie
include("paper_pdf.jl")

const _PAPER_COLORS = ["#1367A1","#BE562A","#007C68","#A5477D","#846600","#675398",
    "#393939","#589127","#9D3A27","#326F78","#6D557A"]
const _PAPER_BETA_COLORS = (fixed="#0072B2",spectral="#D55E00")
const _PAPER_CONTROL_MARKERS = (:circle,:rect,:utriangle,:diamond)
const _PAPER_COMPARISON_FAMILIES = (
    ["explicit_n3_fixed","explicit_n3_spectral"],
    ["lipschitz","regularization","bento_subgradient"],
    ["cg_armijo","cg_nonmonotone"],
    ["tanabe_armijo","bello_explicit","chen_average","peng_max","peng_average","zhao_gumo"])

function _paper_style(s)
    if startswith(s,"explicit_")
        control=parse(Int,split(s,'_')[2][2:end])
        color=endswith(s,"_spectral") ? _PAPER_BETA_COLORS.spectral : _PAPER_BETA_COLORS.fixed
        return (;color,linestyle=:solid,marker=_PAPER_CONTROL_MARKERS[control+1])
    end
    idx=findfirst(==(s),PAPER_ALL_SETTINGS)::Int
    (color=_PAPER_COLORS[mod1(idx,length(_PAPER_COLORS))],
        linestyle=(:dash,:dot,:dashdot)[clamp(cld(idx,length(_PAPER_COLORS)),1,3)],marker=:xcross)
end

function _paper_comparison_style(s)
    s in first(_PAPER_COMPARISON_FAMILIES) && return _paper_style(s)
    colors=("#009E73","#CC79A7","#333333")
    markers=(:circle,:rect,:utriangle,:diamond,:dtriangle,:xcross)
    for (family,color) in zip(_PAPER_COMPARISON_FAMILIES[2:end],colors)
        idx=findfirst(==(s),family)
        isnothing(idx) || return (;color,linestyle=:solid,marker=markers[idx])
    end
    throw(ArgumentError("No comparison style for $s"))
end

# Sample the drawn post-step curve at five log-spaced locations. A global method
# phase keeps markers staggered, including panels with different eligible sets.
function _paper_profile_markers(x,y,xmax,setting;variants=false,count=5)
    order=variants ? PAPER_OURS : vcat(_PAPER_COMPARISON_FAMILIES...)
    index=findfirst(==(setting),order)::Int
    phase=(index-.5)/length(order)
    xx=exp.(log(max(xmax,1.01)).*((collect(0:count-1).+phase)./count))
    yy=[y[clamp(searchsortedlast(x,t),1,length(y))] for t in xx]
    xx,yy
end

function _paper_profiles_figure(path,profiles,settings;variants=false)
    groups=unique(r["group"] for r in profiles)
    isempty(groups) && throw(ArgumentError("Profile populations are required"))
    # One layout unit is 0.01 cm; explicitly scale vector output to PDF points.
    pt_per_unit=72/(2.54*100)
    font(pt)=pt/pt_per_unit
    nrows=cld(length(groups)+1,2)
    height=round(Int,nrows*(variants ? 1480/3 : 520))
    # The final log-tick label overhangs its axis; reserve its half-width at right.
    fig=Figure(size=(1640,height),fontsize=font(8),figure_padding=(font(2),font(10),font(2),font(2)))
    handles=Dict{String,Any}()
    marker_positions=Dict{String,Any}()
    styles=Dict{String,Any}()
    for (i,group) in enumerate(groups)
        row=cld(i,2);column=mod1(i,2)
        pair=GridLayout(fig[row,column])
        Label(pair[1,1:2],paper_group_label(group);fontsize=font(8),tellwidth=false)
        for (j,metric) in enumerate(PAPER_PROFILE_COSTS)
            p=only(filter(r->r["group"]==group && r["metric"]==metric,profiles))
            title=metric=="g_evals" ? rich(rich("g";font=:italic)," evaluations") :
                metric=="primary_seconds" ? "time" : PAPER_METRIC_LABELS[metric]
            xmax=max(2.,maximum((v for r in values(p["ratios"]) for v in r if isfinite(v));init=2.0))
            lastpower=floor(Int,log2(xmax))
            powers=unique([0,cld(lastpower,2),lastpower])
            ticks=(exp2.(powers),[rich("2",superscript(string(power);fontsize=font(7.5))) for power in powers])
            ax=Axis(pair[2,j];title,titlesize=font(7.5),xscale=log2,
                xticks=ticks,xlabel="",ylabel="",
                xlabelsize=font(7.5),ylabelsize=font(7.5),xticklabelsize=font(7.5),yticklabelsize=font(7.5),
                xlabelpadding=font(1),ylabelpadding=font(1),titlegap=font(1),
                xticklabelpad=font(1),yticklabelpad=font(1),xticksize=font(2),yticksize=font(2),
                spinewidth=font(.5),xgridwidth=font(.3),ygridwidth=font(.3),yticks=[0,.5,1])
            for s in p["settings"]
                x,y=profile_curve(p,s)
                push!(x,xmax); push!(y,last(y))
                width_pt=s in ("explicit_n3_fixed","explicit_n3_spectral") ? .9 : .4
                width=font(width_pt)
                style=variants ? _paper_style(s) : _paper_comparison_style(s)
                line=stairs!(ax,x,y;step=:post,linewidth=width,color=style.color,linestyle=style.linestyle)
                mx,my=_paper_profile_markers(x,y,xmax,s;variants)
                marks=scatter!(ax,mx,my;color=style.color,marker=style.marker,markersize=font(2.7),strokewidth=0)
                handles[s]=Any[line,marks]
                get!(get!(marker_positions,group,Dict{String,Any}()),metric,Dict{String,Any}())[s]=mx
                styles[s]=Dict("color"=>style.color,"linestyle"=>string(style.linestyle),
                    "marker"=>string(style.marker),"linewidth_pt"=>width_pt)
            end
            xlims!(ax,1,xmax); ylims!(ax,0,1.02)
        end
        colgap!(pair,font(2));rowgap!(pair,font(1))
    end
    shown=filter(s->haskey(handles,s),settings)
    legendcolumn=isodd(length(groups)) ? (2:2) : (1:2)
    legend_families=[filter(s->s in shown,family) for family in _PAPER_COMPARISON_FAMILIES]
    filter!(!isempty,legend_families)
    if variants
        table=GridLayout(fig[nrows,legendcolumn];tellwidth=false,tellheight=false)
        for (column,rule) in enumerate(("fixed","spectral"))
            Label(table[1,column+1],rule=="fixed" ? "β=1" : "spectral";fontsize=font(7.5))
            for n in 0:3
                s="explicit_n$(n)_$rule"
                haskey(handles,s) || continue
                Legend(table[n+2,column+1],[handles[s]],[""];
                    framevisible=false,labelsize=font(7.5),tellwidth=true,tellheight=true,
                    patchsize=(font(18),font(6)),padding=(0,0,0,0),margin=(0,0,0,0))
            end
        end
        for n in 0:3
            Label(table[n+2,1],"(N$n)";fontsize=font(7.5),halign=:right)
        end
        rowgap!(table,font(2));colgap!(table,font(5))
    else
        Legend(fig[nrows,legendcolumn],[[handles[s] for s in family] for family in legend_families],
            [[PAPER_LABELS[s] for s in family] for family in legend_families],fill(nothing,length(legend_families));
            framevisible=false,labelsize=font(7.5),nbanks=1,tellwidth=false,tellheight=false,
            patchsize=(font(18),font(6)),rowgap=font(.7),colgap=font(3),groupgap=font(3),
            padding=(0,0,0,0),margin=(0,0,0,0))
    end
    for row in 1:nrows
        rowsize!(fig.layout,row,Auto())
    end
    for column in 1:2
        colsize!(fig.layout,column,Auto())
    end
    rowgap!(fig.layout,font(4));colgap!(fig.layout,font(4))
    _paper_save_pdf(path,fig,variants ? "F2_variant_profiles.pdf" : "F1_profiles.pdf";pt_per_unit)
    Dict("width_cm"=>16.4,"height_cm"=>height/100,"minimum_base_font_pt"=>7.5,
        "tick_font_pt"=>7.5,"axis_font_pt"=>7.5,"minimum_tick_exponent_pt"=>7.5,
        "axis_labels"=>["",""],"metric_headings"=>Dict("primary_seconds"=>"time","g_evals"=>"g evaluations"),
        "rows"=>nrows,"columns"=>4,"panels"=>2length(groups),"population_order"=>groups,
        "styles"=>styles,"marker_positions"=>marker_positions,"legend_families"=>legend_families,
        "legend_layout"=>variants ? "control-by-beta table" : "family groups",
        "legend_rows"=>variants ? ["N0","N1","N2","N3"] : shown,
        "legend_columns"=>variants ? ["fixed","spectral"] : ["methods"])
end

function _paper_paths_figure(path,paths)
    view=paper_witness_view(paths)
    # Analytic root and reflected directions for the two model minimizers;
    # these are full model-minimizer endpoints, not the accepted half steps.
    lo,hi=1.,4.;target=inv(3tanh(1.))
    for _ in 1:70
        r=(lo+hi)/2
        coth(r)/r-inv(sinh(r)^2)>target ? (lo=r) : (hi=r)
    end
    r=(lo+hi)/2;s=r*tanh(1.)/tanh(r);w=sqrt(r*r-s*s)
    disk=tanh(r/2)/r
    minimizers=Dict("negative"=>disk.*[s,-w],"positive"=>disk.*[s,w])
    anchors=[[tanh(1.5),0.],[tanh(1.),0.]]
    final_points=[last(p["disk_points"]) for p in view.paths]
    extent=vcat([q for p in view.paths for q in p["disk_points"]],collect(values(minimizers)),anchors)
    xmin,xmax=extrema(first.(extent));ymin,ymax=extrema(last.(extent))
    padx=.07max(xmax-xmin,.1);pady=.12max(ymax-ymin,.1)
    limits=(xmin-padx,xmax+padx,ymin-pady,ymax+pady)
    fig=Figure(size=(850,800),fontsize=19)
    ax=Axis(fig[1,1];aspect=DataAspect(),xlabel="Poincaré disk coordinate 1",ylabel="Poincaré disk coordinate 2")
    center=coth(1.);radius=1/sinh(1.)
    a=acos(clamp((1-center^2-radius^2)/(2center*radius),-1,1))
    arc=range(a,2pi-a;length=300)
    lines!(ax,center .+ radius*cos.(arc),radius*sin.(arc);color=:gray40,linewidth=2,
        linestyle=:dot)
    labels=String[]
    for (idx,p) in enumerate(view.paths)
        side=p["selection"]
        xy=p["disk_points"]
        color=idx==1 ? _PAPER_BETA_COLORS.fixed : _PAPER_BETA_COLORS.spectral
        linestyle=side=="negative" ? :solid : :dash
        label=side=="negative" ? L"First direction $v^-$" : L"First direction $v^+$"
        push!(labels,label)
        lines!(ax,first.(xy),last.(xy);color,linewidth=1.2,linestyle,label)
        if length(xy)>1
            firststep=xy[1:2]
            lines!(ax,first.(firststep),last.(firststep);color,linewidth=4,linestyle)
            scatter!(ax,[xy[2][1]],[xy[2][2]];color,markersize=8)
        end
        q=minimizers[side]
        scatter!(ax,[q[1]],[q[2]];color,marker=:diamond,markersize=17,
            strokecolor=:black,strokewidth=1)
        text!(ax,q[1],q[2];text=side=="negative" ? L"\exp_{x^0}(v^-)" : L"\exp_{x^0}(v^+)",
            align=(:center,side=="negative" ? :top : :bottom),offset=(0,side=="negative" ? -11 : 11),fontsize=17)
        scatter!(ax,[first(last(xy))],[last(last(xy))];color=:white,strokecolor=color,
            strokewidth=2.5,marker=:circle,markersize=13)
    end
    scatter!(ax,first.(anchors),last.(anchors);color=:black,marker=:rect,markersize=11)
    for (i,q) in enumerate(anchors)
        text!(ax,q[1],q[2];text=i==1 ? L"a_1" : L"a_2",offset=(0,11),align=(:center,:bottom),fontsize=19)
    end
    scatter!(ax,[0.],[0.];color=:black,marker=:star5,markersize=16,label="Initial point")
    scatter!(ax,Float64[],Float64[];color=:white,strokecolor=:black,strokewidth=2,
        marker=:circle,markersize=13,label="Final points")
    text!(ax,0.,0.;text=L"x^0",offset=(9,11),align=(:left,:bottom),fontsize=19)
    limits!(ax,limits...)
    Legend(fig[2,1],ax;nbanks=2,labelsize=15,framevisible=false,tellwidth=false,tellheight=true)
    rowgap!(fig.layout,8)
    _paper_save_pdf(path,fig,"F4_paths.pdf")
    Dict("initial_model_minimizers"=>minimizers,"model_minimizer_radius"=>r,
        "anchors"=>anchors,"final_points"=>final_points,"path_legend_labels"=>labels,
        "limits"=>collect(limits),"first_step_linewidth"=>4,"later_linewidth"=>1.2)
end

function _paper_iteration_ticks(lo,hi)
    ticks=sort!(unique([m*10.0^power for power in 0:max(0,ceil(Int,log10(hi))) for m in (1,2,5)
        if lo<=m*10.0^power<=hi]))
    length(ticks)>9 && (ticks=ticks[1:cld(length(ticks),9):end])
    ticks
end

function _paper_rates_figure(path,curves)
    fig=Figure(size=(1080,770),fontsize=17)
    row_titles=String[];panels=Dict{String,Any}[]
    for (i,c) in enumerate(curves)
        title=get(c,"block",i==1 ? "main" : "c1")=="c1" ? "Problem 2 (C¹ variant)" : "Problem 2"
        push!(row_titles,title)
        Label(fig[2i-1,1:2],title;fontsize=19,tellwidth=false)
        for (j,metric) in enumerate(("common_upper","direction_norm_upper"))
            label=j==1 ? L"\min_{j\leq k}\overline{-\Theta_1(x^j)}" : L"\min_{j\leq k}\overline{\|v^j\|}"
            valid=findall(v->v!==nothing && v>0,c[metric])
            isempty(valid) && throw(ArgumentError("A positive finite rate curve is required"))
            x=Float64.(c["k"][valid].+1); y=Float64.(c[metric][valid])
            all(isfinite,x) && all(isfinite,y) || throw(ArgumentError("Rate curves must be finite"))
            xx=[first(x),max(2,maximum(x))]
            exponent=j==1 ? 1.0 : 0.5
            reference=first(y).*(first(x)./xx).^exponent
            xticks=_paper_iteration_ticks(first(xx),last(xx))
            ylo,yhi=extrema([y;reference])
            exponents=collect(floor(Int,log10(ylo)):ceil(Int,log10(yhi)))
            length(exponents)>7 && (exponents=exponents[1:cld(length(exponents),7):end])
            yticks=(10.0.^exponents,[rich("10",superscript(string(e))) for e in exponents])
            ax=Axis(fig[2i,j];xscale=log10,yscale=log10,xlabel=L"k+1",ylabel=label,
                xticks=(xticks,string.(Int.(xticks))),yticks,xticklabelsize=15,yticklabelsize=15)
            lines!(ax,x,y;color="#1367A1",linewidth=2.7)
            length(x)==1 && scatter!(ax,x,y;color="#1367A1",markersize=8)
            lines!(ax,xx,reference;color=:gray35,linestyle=:dash)
            xlims!(ax,first(xx),last(xx))
            push!(panels,Dict("block"=>get(c,"block",nothing),"metric"=>metric,
                "x_ticks"=>xticks,"y_tick_exponents"=>exponents,"reference_exponent"=>-exponent))
        end
    end
    rowgap!(fig.layout,12);colgap!(fig.layout,25)
    _paper_save_pdf(path,fig,"F3_rates.pdf")
    Dict("row_titles"=>row_titles,"panels"=>panels,"reference_legend_count"=>0)
end

function _paper_front_figure(path,fronts;reference_front=nothing)
    isnothing(reference_front) && throw(ArgumentError("the certified SD reference front is required"))
    points=get(reference_front,"points",nothing)
    points isa AbstractVector && length(points)>=2 &&
        all(p->p isa Union{AbstractVector,Tuple} && length(p)==2 && all(x->x isa Real && isfinite(x),p),points) ||
        throw(ArgumentError("The reference front requires at least two finite objective pairs"))
    reference=sort!(deepcopy(points);by=first)
    shown=["explicit_n3_spectral","chen_average","lipschitz","cg_armijo","cg_nonmonotone","scalarization"]
    front=fronts["sd"]
    method_points=Dict(s=>front["settings"][s]["points"] for s in shown)
    allpoints=vcat(reference,[p for s in shown for p in method_points[s]])
    xmin,xmax=extrema(first.(allpoints));ymin,ymax=extrema(last.(allpoints))
    padx=.04max(xmax-xmin,1.);pady=.05max(ymax-ymin,1.)
    limits=[xmin-padx,xmax+padx,ymin-pady,ymax+pady]
    pt_per_unit=72/(2.54*100);font(pt)=pt/pt_per_unit
    fig=Figure(size=(1640,1000),fontsize=font(8),figure_padding=font(3))
    axes=Axis[]
    for (i,s) in enumerate(shown)
        row=cld(i,3);column=mod1(i,3)
        heading=s=="explicit_n3_spectral" ? "Algorithm 1, (N3), spectral" : PAPER_LABELS[s]
        ax=Axis(fig[row,column];xlabel=L"F_1",ylabel=L"F_2",title=heading,
            titlesize=font(8),xlabelsize=font(8),ylabelsize=font(8),
            xticklabelsize=font(7.5),yticklabelsize=font(7.5),titlegap=font(3))
        push!(axes,ax)
        lines!(ax,first.(reference),last.(reference);color=:gray60,linewidth=font(.55))
        style=s=="scalarization" ? (color=_PAPER_BETA_COLORS.fixed,marker=:star5) : _paper_comparison_style(s)
        values=method_points[s]
        isempty(values) || scatter!(ax,first.(values),last.(values);color=style.color,
            marker=style.marker,markersize=font(3.7),strokewidth=font(.15),strokecolor=:white)
        limits!(ax,limits...)
    end
    linkaxes!(axes...)
    rowgap!(fig.layout,font(6));colgap!(fig.layout,font(7))
    _paper_save_pdf(path,fig,"F5_fronts.pdf";pt_per_unit)
    Dict("block"=>"sd","scope"=>"successful merged endpoints with computed reference front",
        "rows"=>2,"columns"=>3,"inset_count"=>0,"panel_settings"=>shown,
        "reference_points"=>length(reference),"limits"=>limits,"panel_limits"=>[copy(limits) for _ in shown],
        "merged_points_by_setting"=>Dict(s=>length(method_points[s]) for s in shown),
        "outside_by_setting"=>Dict(s=>0 for s in shown),"width_cm"=>16.4,"height_cm"=>10.)
end

