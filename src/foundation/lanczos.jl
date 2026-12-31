function _lanczos_ground_state_apply(
    apply_hamiltonian!::Function,
    n::Int;
    krylovdim::Int = 400,
    maxiter::Int = 400,
    tol::Real = 1.0e-10,
    v0::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    n >= 1 || throw(ArgumentError("_lanczos_ground_state_apply requires a nonempty problem"))
    krylovdim >= 2 || throw(ArgumentError("_lanczos_ground_state_apply requires krylovdim >= 2"))
    maxiter >= 1 || throw(ArgumentError("_lanczos_ground_state_apply requires maxiter >= 1"))
    tol > 0 || throw(ArgumentError("_lanczos_ground_state_apply requires tol > 0"))

    if v0 === nothing
        # Numbers without a symmetry. From a start that is even or odd when two electrons change places, only states of the same kind are found.
        v = [0.5 + mod(0.6180339887498949 * k, 1.0) for k in 1:n]
    else
        length(v0) == n || throw(DimensionMismatch("initial Lanczos vector length must match the Hamiltonian dimension"))
        v = Vector{Float64}(v0)
    end

    norm(v) > 0 || throw(ArgumentError("initial Lanczos vector must be nonzero"))
    v ./= norm(v)

    vectors = Vector{Vector{Float64}}()
    push!(vectors, copy(v))
    alpha = Float64[]
    beta = Float64[]
    converged = false
    residual = Inf
    iterations = 0
    best_value = NaN
    previous = zeros(Float64, n)
    scratch = zeros(Float64, n)
    lanczos_vector = zeros(Float64, n)

    maxsteps = min(maxiter, krylovdim, n)
    for step in 1:maxsteps
        iterations = step
        apply_hamiltonian!(scratch, v)
        w = copy(scratch)
        step > 1 && (w .-= beta[end] .* previous)

        a = dot(v, w)
        push!(alpha, a)
        w .-= a .* v

        for basis_vector in vectors
            w .-= dot(basis_vector, w) .* basis_vector
        end

        b = norm(w)
        breakdown = b <= eps(Float64) * norm(scratch)
        # After the first 20 steps look at the result only at every tenth, because this takes longer with every step.
        if breakdown || step == maxsteps || step <= 20 || step % 10 == 0
            # `eigen` fails for some tridiagonal matrices, already with 31 rows.
            small_values, small_vectors = LinearAlgebra.LAPACK.stev!('V', copy(alpha), copy(beta))
            best_value = small_values[1]
            small_vector = small_vectors[:, 1]
        else
            small_vector = nothing
        end

        if !isnothing(small_vector) && (abs(b * small_vector[end]) <= tol || breakdown || step == maxsteps)
            fill!(lanczos_vector, 0.0)
            for j in eachindex(small_vector)
                lanczos_vector .+= small_vector[j] .* vectors[j]
            end
            lanczos_vector ./= norm(lanczos_vector)
            apply_hamiltonian!(scratch, lanczos_vector)
            scratch .-= best_value .* lanczos_vector
            residual = norm(scratch)
            converged = isfinite(residual) && residual <= tol
            (converged || breakdown || step == maxsteps) && break
        end

        push!(beta, b)
        previous = v
        v = w ./ b
        push!(vectors, copy(v))
    end

    return (
        value = best_value,
        vector = lanczos_vector,
        residual = residual,
        iterations = iterations,
        converged = converged,
    )
end
