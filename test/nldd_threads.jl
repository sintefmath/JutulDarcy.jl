using Jutul, JutulDarcy, Test

@testset "NLDD outer scheduling" begin
    n = 3 * Threads.nthreads()
    for scheduler in (:batch, :default, :fair, :static)
        visits = zeros(Int, n)
        JutulDarcy.NLDD.for_each_subdomain_do(n, true, scheduler, false) do i
            # A subdomain solve can invoke Jutul's batched kernels.
            Jutul.batch_ranges(32) do lo, hi
                visits[i] += Int(lo == 1 && hi == 32)
            end
            return true
        end
        @test visits == ones(Int, n)
    end
    visits = zeros(Int, n)
    JutulDarcy.NLDD.for_each_subdomain_do(n, true, :batch, true) do i
        visits[i] += 1
        return false
    end
    # Each contiguous block stops at its first failed solve.
    @test sum(visits) == Threads.nthreads()
end
