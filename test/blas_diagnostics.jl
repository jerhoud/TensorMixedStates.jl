# Run by CI before the tests, to tell the machine apart from the code when the time of a job
# changes: the processor, the BLAS library and the kernels it picked, and the time of small
# complex products and SVDs, the sizes MPS of a few sites give, with the default number of
# BLAS threads and with one.
using LinearAlgebra, Libdl, Printf

println("Julia ", VERSION, ", ", Sys.MACHINE, ", ", Sys.CPU_THREADS, " logical cores, ",
        Threads.nthreads(), " Julia threads")
println("CPU: ", Sys.cpu_info()[1].model)
println("BLAS: ", BLAS.get_config())
println("OPENBLAS_CORETYPE = ", get(ENV, "OPENBLAS_CORETYPE", "(unset)"),
        ", OPENBLAS_NUM_THREADS = ", get(ENV, "OPENBLAS_NUM_THREADS", "(unset)"))
for lib in BLAS.get_config().loaded_libs
    handle = Libdl.dlopen(lib.libname)
    for name in (:openblas_get_corename64_, :openblas_get_corename)
        f = Libdl.dlsym(handle, name; throw_error = false)
        if f !== nothing
            println("OpenBLAS core: ", unsafe_string(ccall(f, Ptr{UInt8}, ())))
            break
        end
    end
end

# the shortest of several timings, each one repeating the operation for about 0.05 s
function best_time(f)
    f()
    reps = max(1, round(Int, 0.05 / max(@elapsed(f()), 1e-7)))
    return minimum(@elapsed(for _ in 1:reps; f(); end) / reps for _ in 1:5)
end

default_threads = BLAS.get_num_threads()
for nt in unique((default_threads, 1))
    BLAS.set_num_threads(nt)
    for n in (8, 32, 128, 256)
        a, b, c = randn(ComplexF64, n, n), randn(ComplexF64, n, n), zeros(ComplexF64, n, n)
        tmul = best_time(() -> mul!(c, a, b))
        tsvd = best_time(() -> svd(a))
        @printf("BLAS threads %d, n = %3d: product %.3g s, svd %.3g s\n", nt, n, tmul, tsvd)
    end
end
BLAS.set_num_threads(default_threads)
