# The determinant of terms and polynomials is implemented by StarAlgebras.
function LinearAlgebra.det(M::AbstractMatrix{<:AbstractMonomialLike})
    return LinearAlgebra.det(map(term, M))
end

# LinearAlgebra.det(::Symmetric) uses a numerical factorization.
function LinearAlgebra.det(
    M::LinearAlgebra.Symmetric{T},
) where {T<:AbstractMonomialLike}
    return invoke(LinearAlgebra.det, Tuple{AbstractMatrix{T}}, M)
end
