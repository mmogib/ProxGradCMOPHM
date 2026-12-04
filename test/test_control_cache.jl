@testset "Control oracle types remain bounded with history" begin
    P=ProxGradCMOPHM
    previous=P._cached_vector(bits->[bits])
    nested=P._cached_vector(let old=previous
        bits->old(bits).+1
    end)
    @test typeof(previous)===typeof(nested)
    function wrap(old)
        P._cached_vector(bits->old(bits).+1)
    end
    chain=Any[previous]
    for _ in 1:8
        push!(chain,wrap(last(chain)))
    end
    @test length(unique(typeof.(chain)))==1
    println("Control cache history types: ",length(unique(typeof.(chain))),
        "; signature lengths: ",length.(string.(typeof.(chain))))
    @test nested(53)==[54]
    @test nested(128)==[129]
end

@testset "Precision caches evaluate each level once" begin
    P=ProxGradCMOPHM
    evaluations=Int[]
    oracle=P._cached_vector(bits->(push!(evaluations,bits); [bits]))
    @test oracle(53)==oracle(53)==[53]
    @test oracle(128)==oracle(128)==[128]
    @test evaluations==[53,128]
end

@testset "Long synthetic control histories retain refinable enclosures" begin
    P=ProxGradCMOPHM; R=Rational{BigInt}
    for control in (:N1,:N3)
        previous=P._cached_vector(bits->P.interval_scope((C,T)->[C(0),C(0)],bits))
        reference=R[0,0]; Q=R(1); average=R[0,0]; F=R[0,0]
        for _ in 1:2000
            a=P._cached_vector(let old=previous
                bits->P.interval_scope((C,T)->old(bits)+[C(1),C(2)],bits)
            end)
            Qnew=1+(3//4)*Q
            retention=control==:N1 ? 3//4 : 1-inv(Qnew)
            previous=P._cached_vector(let aa=a,rr=retention
                bits->P.interval_scope((C,T)->C(rr)*aa(bits),bits)
            end)
            if control==:N1
                reference=retention*(reference+R[1,2])
            else
                F-=R[1,2]
                average=(1-inv(Qnew))*average+inv(Qnew)*F
                reference=average-F
            end
            Q=Qnew
            previous(53)
        end
        for bits in (53,128,512)
            bounds=P._bounds.(previous(bits))
            @test all(P._exact_rational(bounds[i][1])<=reference[i]<=
                P._exact_rational(bounds[i][2]) for i in eachindex(reference))
        end
    end
end

@testset "Cache misses check the budget before and after evaluation" begin
    P=ProxGradCMOPHM; expired=Ref(true); evaluations=Ref(0)
    checkpoint=()->(expired[] && throw(P.ModelBudgetError(:fail_time,"unit deadline")))
    oracle=P._cached_vector(bits->begin
        evaluations[]+=1
        expired[]=true
        [bits]
    end;checkpoint)
    @test_throws P.ModelBudgetError oracle(53)
    @test evaluations[]==0
    expired[]=false
    @test_throws P.ModelBudgetError oracle(53)
    @test evaluations[]==1
    expired[]=false
    @test_throws P.ModelBudgetError oracle(53)
    @test evaluations[]==2
end
