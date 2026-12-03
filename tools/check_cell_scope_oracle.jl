using SAIS402Beta, Test
const S=SAIS402Beta
rows=S.readjson(ARGS[1])
@testset "Python v4.0.3 metadata parity" begin
    for row in rows
        result=S.convergence_evidence(row["summary"],row["config"],row["calculation"])
        @test result==row["expected"]
    end
end
