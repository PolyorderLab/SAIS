using SAIS402Beta, Test
const S=SAIS402Beta
@testset "Output isolation" begin
    mktempdir() do p
        batch=joinpath(p,"cases.json");S.writejson(batch,S.D(cases=[S.D(id="one",input=p)]))
        @test_throws ErrorException S.run_batch(batch,p)
        @test_throws ErrorException S.run_batch(batch,joinpath(p,"nested"))
        @test !ispath(joinpath(p,"nested"))
        @test S.resolved_output(joinpath(p,"a","b"))==joinpath(realpath(p),"a","b")
    end
end
