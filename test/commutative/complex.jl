if !@isdefined(Mod)
    include("../SimplePolynomials.jl")
    import .SimplePolynomials as Mod
    include("../utils.jl")
end

@testset "ComplexPoly" begin
    Mod.@polyvar a
    @test isreal(a)
    @test !isrealpart(a)
    @test !isimagpart(a)
    @test !isconj(a)
    @test ordinary_variable(a) == a
    @test conj(a) == real(a) == a
    @test iszero(imag(a))
    @test isreal(a^3 + 5a^2 + 4a)
    @test !isreal(a^3 + 5im * a^2 + 4a)

    Mod.@complex_polyvar x y
    @test !isreal(x)
    @test !isrealpart(x) &&
          !isrealpart(conj(x)) &&
          isrealpart(real(x)) &&
          !isrealpart(imag(x))
    @test !isimagpart(x) &&
          !isimagpart(conj(x)) &&
          !isimagpart(real(x)) &&
          isimagpart(imag(x))
    @test !isconj(x) && isconj(conj(x)) && !isconj(real(x)) && !isconj(imag(x))
    @test ordinary_variable(conj(x)) ==
          ordinary_variable(real(x)) ==
          ordinary_variable(imag(x)) ==
          ordinary_variable(x)
    @testset "show" begin
        struct SymbolVar <: MP.AbstractVariable end
        struct SymbolConjVar <: MP.AbstractVariable end
        Base.isreal(::Union{SymbolVar,SymbolConjVar}) = false
        MP.name_base_indices(::Union{SymbolVar,SymbolConjVar}) = (:xy, (1, 2))
        MP.isconj(::SymbolConjVar) = true
        @test sprint(show, SymbolVar()) == "xy₁₋₂"
        @test sprint(show, SymbolConjVar()) == "x̅y̅₁₋₂"
    end
    @test conj(x) != x && conj(conj(x)) == x
    @test real(x) == real(conj(x))
    @test imag(conj(x)) == -imag(x)
    @test real(x * conj(x)) == real(x)^2 + imag(x)^2
    @test real(x + conj(x)) == 2real(x)
    @test iszero(imag(x + conj(x)))
    @test iszero(real(x - conj(x)))
    @test imag(x - conj(x)) == 2imag(x)
    @testset "Complex substitution and coefficient parts" begin
        for v in (x, conj(x), real(x), imag(x)), value in (2 + 3im, y + 1)
            expected =
                v == x ? value :
                isconj(v) ? conj(value) :
                isrealpart(v) ? real(value) : imag(value)
            @test subs(v, x => value) == expected
            @test subs(v, [x] => [value]) == expected
        end
        for p in ((3 + 4im) * a, (3 + 4im) * a + 5)
            original = copy(p)
            @test real(p) == 3a + (p isa AbstractTerm ? 0 : 5)
            @test imag(p) == 4a
            @test coefficient_type(real(p)) === Int
            @test p == original
        end
        p = zero((3 + 4im) * a + 5)
        for f in (real, imag)
            @test iszero(f(p))
            @test variables(f(p)) == variables(p)
            @test coefficient_type(f(p)) === Int
        end
    end
    @test !isreal(x^3 + 5x^2 + 4x)
    @test isreal(a^3 + 5a^2 + 4a + x^0)
    @test conj(7x^3 + 6y^2 - (3 + im)x + 8a) ==
          7conj(x)^3 + 6conj(y)^2 - (3 - im) * conj(x) + 8a
    @test conj(monomial_vector([x, y, x * y^3, y * x^4])) ==
          monomial_vector([conj(x), conj(y), conj(x * y^3), conj(y * x^4)])
    @test real(x * y^2 * a) ==
          (
        real(x) * real(y)^2 - imag(x) * 2 * real(y) * imag(y) -
        real(x) * imag(y)^2
    ) * a
    @test imag(x * y^2 * a) ==
          (
        imag(x) * real(y)^2 + real(x) * 2 * real(y) * imag(y) -
        imag(x) * imag(y)^2
    ) * a
    herm = [a x+y^2; conj(x)+conj(y)^2 x^2+conj(x)^2]
    @test herm == herm'

    @test degree_complex(x * y^2 * conj(y)^3) == 3
    @test degree_complex(x * y^2 * conj(y)^3, x) == 1
    @test degree_complex(x * y^2 * conj(y)^3, y) == 3
    @test degree_complex(a^5 * x * y^2 * conj(y)^4) == 9
    @test degree_complex(a^5 * x * y^2 * conj(y)^2) == 8
    @test halfdegree(x * y^2 * conj(y^3)) == 3
    @test halfdegree(x * a^5 * conj(y^2)) == 5
    @test halfdegree(x^2 * a^5 * conj(y^2)) == 5
    @test ordinary_variable([x, y, conj(x), a, real(x), imag(y)]) == [x, y, a]

    @test subs(4x + 8y^2 - 6x^3, [x, y] => [2 + 4im, 9 - im]) ==
          (1176 - 32im) * x^0
    # the following are currently not supported by DP (substitution variables may
    # only be the ordinary_variable, not a conjugate or real/imaginary part)
    @test_broken subs(4x + 8y^2 - 6x^3, [x, conj(y)] => [2 + 4im, 9 - im]) ==
                 (1176 + 256im) * x^0
    @test_broken subs(4x + 8y^2 - 6x^3, [x, real(y)] => [2 + 4im, 9]) ==
                 1184 + 112im + 144im * imag(y) - 8imag(y)^2
    @test_broken subs(
        4x + 8y^2 - 6x^3,
        [x, real(y)] => [2 + 4im, 9 + 0 * x^0],
    ) == 1184 + 112im + 144im * imag(y) - 8imag(y)^2

    @testset "Symmetric and Hermitian" begin
        p = a + 1
        P = typeof(p)
        @test LinearAlgebra.symmetric_type(P) == P
        @test LinearAlgebra.issymmetric(p)
        @test LinearAlgebra.symmetric(p, :U) === p
        @test LinearAlgebra.symmetric(p, :L) === p
        @test LinearAlgebra.hermitian_type(P) == P
        @test LinearAlgebra.ishermitian(p)
        @test LinearAlgebra.hermitian(p, :U) === p
        @test LinearAlgebra.hermitian(p, :L) === p
        @test !LinearAlgebra.ishermitian(a + im)
        r = 2.0a + 1
        @test @inferred(LinearAlgebra.hermitianpart(r)) === r
        for v in (a, a^2, typemax(Int) * a, p)
            h = @inferred LinearAlgebra.hermitianpart(v)
            @test h == polynomial(v, Float64)
            @test coefficient_type(h) === Float64
        end
        q = x + 1
        @test @inferred(transpose(x^2)) == x^2
        @test @inferred(transpose(q)) == q
        @test !LinearAlgebra.ishermitian(q)
        @test @inferred(LinearAlgebra.hermitianpart(x)) == (x + conj(x)) / 2
        h = @inferred LinearAlgebra.hermitianpart((3 + 4im) * a)
        @test h == 3a
        @test coefficient_type(h) === ComplexF64
        @test @inferred(LinearAlgebra.hermitianpart(q)) == (x + conj(x)) / 2 + 1
        err = ErrorException(
            "Complex-valued polynomials cannot be interpreted as hermitian scalars",
        )
        @test_throws err LinearAlgebra.hermitian(q, :U)
        @test_throws err LinearAlgebra.hermitian(q, :L)
    end
end
