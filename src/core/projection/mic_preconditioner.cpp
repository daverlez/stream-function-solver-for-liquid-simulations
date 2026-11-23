#include <algorithm>
#include <cmath>

#include "core/projection/mic_preconditioner.hpp"

namespace sfs {

void MicPreconditioner::m_factorize(const SparseMatrix& A) {
    m_lower = A.triangularView<Eigen::Lower>();
    m_lower.makeCompressed();
    const auto* start = m_lower.outerIndexPtr();
    const auto* row = m_lower.innerIndexPtr();
    Real* value = m_lower.valuePtr();
    const VecX diagonalOfA = A.diagonal();
    VecX pivot = diagonalOfA;

    for (Index k = 0; k < m_lower.cols(); ++k) {
        const Index first = start[k];
        const Index last = start[k + 1];
        if (pivot[k] < m_safety * diagonalOfA[k]) pivot[k] = diagonalOfA[k];
        const Real diagonal = std::sqrt(pivot[k]);
        value[first] = diagonal;
        for (Index p = first + 1; p < last; ++p) value[p] /= diagonal;

        for (Index p = first + 1; p < last; ++p) {
            const Index j = row[p];
            pivot[j] -= value[p] * value[p];
            for (Index q = p + 1; q < last; ++q) {
                const Index i = row[q];
                const Real update = value[q] * value[p];
                const auto* begin = row + start[j];
                const auto* end = row + start[j + 1];
                const auto* entry = std::lower_bound(begin, end, i);
                if (entry != end && *entry == i) {
                    value[entry - row] -= update;
                } else {
                    pivot[i] -= m_tuning * update;
                    pivot[j] -= m_tuning * update;
                }
            }
        }
    }
}

VecX MicPreconditioner::m_apply(const VecX& b) const {
    const auto* start = m_lower.outerIndexPtr();
    const auto* row = m_lower.innerIndexPtr();
    const Real* value = m_lower.valuePtr();
    const Index n = m_lower.cols();
    VecX x = b;

    for (Index k = 0; k < n; ++k) {
        x[k] /= value[start[k]];
        for (Index p = start[k] + 1; p < start[k + 1]; ++p) x[row[p]] -= value[p] * x[k];
    }
    for (Index k = n - 1; k >= 0; --k) {
        Real sum = x[k];
        for (Index p = start[k] + 1; p < start[k + 1]; ++p) sum -= value[p] * x[row[p]];
        x[k] = sum / value[start[k]];
    }

    return x;
}

}
