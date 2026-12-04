using Test, SHA, JSON

@testset "Published artifact checksums" begin
    include(joinpath(@__DIR__,"..","analysis","output_checks.jl"))
    mktempdir() do dir
        path=joinpath(dir,"figure.pdf")
        write(path,"example figure bytes")
        expected=Dict("figure.pdf"=>Dict("sha256"=>bytes2hex(sha256(read(path)))))
        report=OutputChecks.check_outputs(dir,expected)
        @test report["figure.pdf"].matches
        original=read(path)
        write(path,"changed figure bytes")
        @test !OutputChecks.check_outputs(dir,expected)["figure.pdf"].matches
        @test read(path)!=original
        rm(path)
        @test !OutputChecks.check_outputs(dir,expected)["figure.pdf"].matches
        @test_throws ArgumentError OutputChecks.check_outputs(dir,Dict("../escape"=>Dict("sha256"=>repeat("0",64))))
    end
end

@testset "Downloaded asset checksums" begin
    mktempdir() do dir
        write(joinpath(dir,"numerics.sqlite"),"bounded asset bytes")
        digest=bytes2hex(sha256(read(joinpath(dir,"numerics.sqlite"))))
        manifest=joinpath(dir,"SHA256SUMS")
        write(manifest,digest*"  numerics.sqlite\n")
        @test OutputChecks.check_assets(dir)["numerics.sqlite"].matches
        write(joinpath(dir,"numerics.sqlite"),"corrupted asset")
        @test !OutputChecks.check_assets(dir)["numerics.sqlite"].matches
        write(manifest,digest*"  ../escape\n")
        @test_throws ArgumentError OutputChecks.check_assets(dir)
        write(manifest,"not a checksum\n")
        @test_throws ArgumentError OutputChecks.check_assets(dir)
        write(manifest,"")
        @test_throws ArgumentError OutputChecks.check_assets(dir)
    end
end
