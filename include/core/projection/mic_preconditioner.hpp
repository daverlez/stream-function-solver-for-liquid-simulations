#pragma once

#include "core/common/types.hpp"

namespace sfs {

/*
 * Modified incomplete Cholesky preconditioner with zero fill-in, MIC(0), for a symmetric positive
 * definite matrix A stored with both triangles. It follows the interface of Eigen's
 * DiagonalPreconditioner, so it can be used as Eigen::ConjugateGradient<..., MicPreconditioner>.
 *
 * A is approximated by L L^T, where L has the sparsity pattern of the lower triangle of A:
 *  - fill-in       entries the exact factorization would create outside of that pattern are
 *                  dropped, and a fraction (tuning) of them is moved onto the diagonal, so that
 *                  L L^T keeps the row sums of A
 *  - safety        if a pivot drops below safety times the diagonal of A, the diagonal of A is
 *                  used instead
 *
 * tuning = 0.97 and safety = 1.0 are the values of the paper. With safety = 1.0, a pivot is never
 * smaller than the diagonal of A, which keeps the factorization stable on the stream function
 * matrix (its off-diagonal entries have both signs); safety = 0.25 (Bridson 2008) makes the solve
 * diverge there.
 */
class MicPreconditioner {
public:
    using StorageIndex = SparseMatrix::StorageIndex;
    enum { ColsAtCompileTime = Eigen::Dynamic, MaxColsAtCompileTime = Eigen::Dynamic };

    MicPreconditioner() = default;

    template <typename MatrixType>
    explicit MicPreconditioner(const MatrixType& A) {
        compute(A);
    }

    [[nodiscard]] Index rows() const { return m_lower.rows(); }
    [[nodiscard]] Index cols() const { return m_lower.cols(); }

    template <typename MatrixType>
    MicPreconditioner& analyzePattern(const MatrixType&) {
        return *this;
    }

    template <typename MatrixType>
    MicPreconditioner& factorize(const MatrixType& A) {
        m_factorize(SparseMatrix(A));
        return *this;
    }

    template <typename MatrixType>
    MicPreconditioner& compute(const MatrixType& A) {
        return factorize(A);
    }

    /*
     * Writes (L L^T)^-1 b into x, with one forward and one backward substitution.
     */
    template <typename Rhs, typename Dest>
    void _solve_impl(const Rhs& b, Dest& x) const {
        x = m_apply(b);
    }

    template <typename Rhs>
    Eigen::Solve<MicPreconditioner, Rhs> solve(const Eigen::MatrixBase<Rhs>& b) const {
        return Eigen::Solve<MicPreconditioner, Rhs>(*this, b.derived());
    }

    [[nodiscard]] Eigen::ComputationInfo info() const { return Eigen::Success; }

private:
    void m_factorize(const SparseMatrix& A);
    [[nodiscard]] VecX m_apply(const VecX& b) const;

    static constexpr Real m_tuning = 0.97;
    static constexpr Real m_safety = 1.0;

    SparseMatrix m_lower;
};

}
