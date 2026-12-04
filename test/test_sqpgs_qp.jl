using SparseArrays
@testset "SQP-GS original-data QP candidate checks" begin
    candidate_defined=isdefined(ProxGradCMOPHM,:_sqpgs_qp_candidate)
    @test candidate_defined
    @test isdefined(ProxGradCMOPHM,:_sqpgs_qp_warmup!)
    if candidate_defined
        P=ProxGradCMOPHM
        # min d^2/2+t, d-t<=0. The feasible zero step has t=0.
        H=reshape([1.0],1,1); cost=[0.0,1.0]
        A=sparse(reshape([1.0,-1.0],1,2)); b=[0.0]
        exact=P._sqpgs_qp_residuals(H,cost,A,b,1,[-1.0,-1.0],[1.0];
            feasible_primal=zeros(2))
        @test exact.accepted
        @test exact.duality_gap_residual==0.0
        # A candidate can satisfy the old 1e-8 scaled KKT checks while its
        # objective is detectably worse than the feasible zero step.
        inaccurate=P._sqpgs_qp_residuals(reshape([1e-12],1,1),[0.0,1.0],
            sparse(reshape([0.0,-1.0],1,2)),[0.0],1,[1e3,0.0],[1.0];
            feasible_primal=zeros(2))
        @test inaccurate.dual_residual<1e-8
        @test !inaccurate.accepted
        @test inaccurate.zero_step_objective_excess>1e-8
        shifted_inaccurate=P._sqpgs_qp_residuals(reshape([1e-12],1,1),[0.0,1.0],
            sparse(reshape([0.0,-1.0],1,2)),[-1e8],1,[1e3,1e8],[1.0];
            feasible_primal=[0.0,1e8])
        @test !shifted_inaccurate.accepted
        @test shifted_inaccurate.zero_step_objective_excess≈5e-7 atol=1e-20
    end
end

@testset "SQP-GS QP fallback retains precision required by its checks" begin
    P=ProxGradCMOPHM
    P._sqpgs_qp_warmup!()
    # A positive definite QP whose nearly cancelling coordinates lose required
    # stationarity accuracy when a valid native solution is rounded to Float64.
    H=[1.0 1.0-2.0^-52;1.0-2.0^-52 1.0];g=[sqrt(2.),pi]
    cost=[0.0,0.0,0.1];A=sparse(reshape([g...,-1.0],1,3));b=[0.0]
    w=P._SQPGSWork(nothing,nothing,time,nothing,time()+120.0,
        0,0,0,0,0,0,0,Dict{Symbol,Any}())
    raw=setprecision(BigFloat,256) do
        P._sqpgs_qp_native(w,H,cost,A,b,2,BigFloat;shift=zeros(3))
    end
    native=P._sqpgs_qp_residuals(H,cost,A,b,2,raw.primal,raw.dual;
        feasible_primal=zeros(3))
    rounded=P._sqpgs_qp_residuals(H,cost,A,b,2,
        Float64.(raw.primal),Float64.(raw.dual);feasible_primal=zeros(3))
    @test raw.status==P.Clarabel.SOLVED
    @test native.accepted
    @test !rounded.accepted
    expected=-BigFloat(cost[end])*(BigFloat.(H)\BigFloat.(g))
    @test raw.primal[1:2]≈expected rtol=big"1e-18"
end

@testset "SQP-GS equivalent QP coordinates" begin
    transform_defined=isdefined(ProxGradCMOPHM,:_sqpgs_qp_transform)
    @test transform_defined
    if transform_defined
        P=ProxGradCMOPHM
        H=[2.0 0.5;0.5 1e6]; c=[0.0,0.0,0.1,1.0]
        A=sparse([2.0 -3.0 -1.0 0.0;-1.0 4.0 0.0 -1.0;
            0.0 0.0 0.0 -1.0]); b=[-10.0,2.0,0.0]
        v0=[0.0,0.0,10.0,0.0]
        t=P._sqpgs_qp_transform(H,c,A,b,2,v0)
        y=[0.1,-0.2,0.3,0.4]; zhat=[0.3,0.2,0.1]
        v=v0+t.variables*y; z=t.rows.*zhat
        @test A*v-b≈(t.A*y-t.rhs)./t.rows
        @test dot(v[1:2],H*v[1:2])/2+dot(c,v)≈
            dot(y[1:2],t.H*y[1:2])/2+dot(t.cost,y)+dot(c,v0)
        @test A'*z≈transpose(inv(t.variables))*(t.A'*zhat)
        @test all(>(0),t.rows)
    end
end

@testset "SQP-GS ill-conditioned QP candidate" begin
    if isdefined(ProxGradCMOPHM,:_sqpgs_qp_candidate)
        P=ProxGradCMOPHM
        warmup=P._sqpgs_qp_warmup!()
        @test warmup.qp_solves==3
        @test warmup.modes==(:native,:scaled,:bigfloat)
        @test warmup.core_bigfloat_consumed
        # This QP has a unique minimizer despite 1e20 Hessian conditioning.
        # Both epigraph auxiliaries and the returned dual use original units.
        H=[1e-12 0.0;0.0 1e8]; g=[-1e-12,-100.0]
        cost=[0.0,0.0,0.1]; A=sparse(reshape([g...,-1.0],1,3)); b=[0.0]
        w=P._SQPGSWork(nothing,nothing,time,nothing,time()+120.0,0,0,0,0,0,0,0,
            Dict{Symbol,Any}())
        q=P._sqpgs_qp_candidate(w,H,cost,A,b,2;feasible_primal=zeros(3))
        r=P._sqpgs_qp_residuals(H,cost,A,b,2,q.primal,q.dual;
            feasible_primal=zeros(3))
        @test r.accepted
        @test q.primal[2]≈1e-7 atol=1e-12
        @test q.dual≈[0.1] atol=1e-10
        @test w.qp_solves>=1
        @test max(r.primal_residual,r.dual_residual,r.dual_sign_residual,
            r.complementarity_residual)<=1e-8
        @test r.duality_gap_residual<=1e-10
        @test r.zero_step_objective_excess<=1e-10
    end
end
