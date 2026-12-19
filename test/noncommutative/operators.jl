if !@isdefined(Mod)
    import DynamicPolynomials as Mod
    include("../utils.jl")
end

import StarAlgebras as SA

@testset "Mixed commutativity (DynamicPolynomials#219)" begin
    Mod.@polyvar x
    Mod.@ncpolyvar s
    A, B = MP.variable_union_type(x), MP.variable_union_type(s)
    err_xs = ArgumentError("Cannot combine variables of type $A and $B.")
    err_sx = ArgumentError("Cannot combine variables of type $B and $A.")
    for p in (x, x^2, 2x, x + 1), q in (s, s^2, 3s, s + 1)
        for op in (+, -, *)
            @test_throws err_xs op(p, q)
            @test_throws err_sx op(q, p)
        end
    end
    for op in (+, -, min, max)
        @test_throws err_xs map_exponents(op, x, s)
        @test_throws err_sx map_exponents(op, s, x)
    end
    for (a, b) in (([x], [s]), (typeof(x)[], typeof(s)[]))
        @test_throws err_xs MP.promote_variables_with_maps(a, b)
        @test_throws err_sx MP.promote_variables_with_maps(b, a)
    end
end

@testset "Transpose" begin
    Mod.@ncpolyvar x y
    m = x^2 * y
    t = (2 + 3im) * m
    p = t + y * x^2
    @test @inferred(transpose(m)) == y * x^2
    @test @inferred(transpose(t)) == (2 + 3im) * y * x^2
    @test @inferred(transpose(p)) == (2 + 3im) * y * x^2 + m
    @test transpose(transpose(p)) == p
    @test adjoint(p) == conj(transpose(p))
    @test !LinearAlgebra.issymmetric(p)
    @test LinearAlgebra.issymmetric(m + y * x^2)
end

@testset "Hermitian part" begin
    Mod.@ncpolyvar x y
    m = x^2 * y
    @test @inferred(adjoint(m)) == y * x^2
    @test !LinearAlgebra.ishermitian(m)
    @test @inferred(LinearAlgebra.hermitianpart(m)) == (m + y * x^2) / 2
    p = 2.0m + x
    @test @inferred(LinearAlgebra.hermitianpart(p)) == m + y * x^2 + x
    p = m + typemax(Int) * x
    @test @inferred(LinearAlgebra.hermitianpart(p)) ==
          (m + y * x^2) / 2 + Float64(typemax(Int)) * x
end

@testset "Product with non-commutative monomials and variables" begin
    Mod.@ncpolyvar x y z
    m1 = x * (y * x)
    @test variables(m1)[1] == x
    @test variables(m1)[2] == y
    @test variables(m1)[3] == x
    @test all(exponents(m1) .== 1)
    m2 = y * (y * x)
    @test variables(m2)[1] == y
    @test variables(m2)[2] == x
    @test collect(exponents(m2)) == [2, 1]
    for m3 in [
        (x * x) * (y^2 * x),
        (x * x * y) * (y * x),
        x * (x * y^2 * x),
        (x^2 * y^2) * x,
    ]
        @test variables(m3)[1] == x
        @test variables(m3)[2] == y
        @test variables(m3)[3] == x
        @test collect(exponents(m3)) == [2, 2, 1]
    end
    mv = monomial_vector([x, y, x * y])
    @test mv == [y, x, x * y]
    @test x * mv == [x * y, x^2, x^2 * y]
    @test mv * x == [y * x, x^2, x * y * x]
    @test y^2 * mv == [y^3, y^2 * x, y^2 * x * y]
    @test mv * y^2 == [y^3, x * y^2, x * y^3]
    m4 = y * x^2
    @test variables(m4)[1] == y
    @test variables(m4)[2] == x
    @test collect(exponents(m4)) == [1, 2]

    @test (x * y) * (3x^2 + 2x * y + 4y^2) ==
          3x * y * x^2 + 2x * y * x * y + 4x * y^3

    P = [
        2 3 4
        3 4 5
        4 5 6
    ]
    Q = [
        4 3 5
        3 2 4
        5 4 6
    ]
    p = @inferred polynomial(P, [x * y, x^2, y^2])
    # In v' * P * v, the first entry of v' is y * x.
    expected =
        y * x * (2x * y + 3x^2 + 4y^2) +
        x^2 * (3x * y + 4x^2 + 5y^2) +
        y^2 * (4x * y + 5x^2 + 6y^2)
    @test p == expected
    @test LinearAlgebra.ishermitian(p)
    p = @inferred polynomial(
        Q[3:-1:1, 3:-1:1],
        monomial_vector([x * y, x^2, y^2]),
    )
    @test p == expected
    q = @inferred polynomial(zeros(Float64, 0, 0), empty_monomial_vector(x))
    @test q isa AbstractPolynomialLike{Float64}
    @test q == 0
end
@testset "Noncommutative quadratic" begin
    Mod.@ncpolyvar x[1:2]
    Q = Hermitian([4 2-3im; 2+3im 1])
    p = 1x[1]^2 + (2 + 3im) * x[1] * x[2] + (2 - 3im) * x[2] * x[1] + 4x[2]^2
    @test polynomial(Q[2:-1:1, 2:-1:1], x) == p
    @test polynomial(Q, monomial_vector(x)) == p
end
@testset "Noncommutative polynomial in a SubBasis" begin
    Mod.@ncpolyvar x y
    b = MP.SubBasis{MP.Monomial}([x, y])
    q = SA.algebra_element([1, 2], b)
    @test typeof(q) == MP.algebra_element_type(Vector{Int}, typeof(b))
    p = sum([1, 2] .* MP.keys_as_monomials(b))
    @test q * q == p * p
    @test q' * q == p' * p
    @test q + x == p + x
    @test x * q == x * p
    @test sprint(show, b) == "SubBasis{Monomial}([y, x])"
end
