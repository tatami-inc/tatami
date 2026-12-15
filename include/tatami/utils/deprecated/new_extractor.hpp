#ifndef TATAMI_NEW_EXTRACTOR_HPP
#define TATAMI_NEW_EXTRACTOR_HPP

#include <memory>
#include <type_traits>

#include "../../base/Matrix.hpp"

namespace tatami {

template<bool oracle_, typename Index_>
using MaybeOracle = typename std::conditional<oracle_, std::shared_ptr<const Oracle<Index_> >, bool>::type;

template<bool sparse_, bool oracle_, typename Value_, typename Index_, typename ... Args_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor_base(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle,
    Args_&&... args
) {
    if constexpr(sparse_) {
        if constexpr(oracle_) {
            return matrix.sparse(row, std::move(oracle), std::forward<Args_>(args)...);
        } else {
            return matrix.sparse(row, nullptr, std::forward<Args_>(args)...);
        }
    } else {
        if constexpr(oracle_) {
            return matrix.dense(row, std::move(oracle), std::forward<Args_>(args)...);
        } else {
            return matrix.dense(row, nullptr, std::forward<Args_>(args)...);
        }
    }
}

template<bool sparse_, bool oracle_, typename Value_, typename Index_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle,
    const tatami::Options& opt
) {
    return new_extractor_base<sparse_, oracle_>(matrix, row, std::move(oracle), opt);
}

template<bool sparse_, bool oracle_, typename Value_, typename Index_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle,
    Index_ block_start,
    Index_ block_length,
    const tatami::Options& opt
) {
    return new_extractor_base<sparse_, oracle_>(matrix, row, std::move(oracle), block_start, block_length, opt);
}

template<bool sparse_, bool oracle_, typename Value_, typename Index_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle,
    VectorPtr<Index_> indices_ptr,
    const tatami::Options& opt
) {
    return new_extractor_base<sparse_, oracle_>(matrix, row, std::move(oracle), std::move(indices_ptr), opt);
}


template<bool sparse_, bool oracle_, typename Value_, typename Index_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle
) {
    return new_extractor<sparse_, oracle_>(matrix, row, std::move(oracle), tatami::Options()); 
}

template<bool sparse_, bool oracle_, typename Value_, typename Index_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle,
    Index_ block_start,
    Index_ block_length
) {
    return new_extractor<sparse_, oracle_>(matrix, row, std::move(oracle), block_start, block_length, tatami::Options()); 
}

template<bool sparse_, bool oracle_, typename Value_, typename Index_>
std::unique_ptr<Extractor<sparse_, oracle_, Value_, Index_> > new_extractor(
    const Matrix<Value_, Index_>& matrix,
    const bool row,
    MaybeOracle<oracle_, Index_> oracle,
    VectorPtr<Index_> indices_ptr
) {
    return new_extractor<sparse_, oracle_>(matrix, row, std::move(oracle), std::move(indices_ptr), tatami::Options()); 
}

template<bool sparse_, bool oracle_, typename Value_, typename Index_, typename ... Args_>
auto new_extractor(const Matrix<Value_, Index_>* ptr, bool row, tatami::MaybeOracle<oracle_, Index_> oracle, Args_&&... args) {
    return new_extractor<sparse_, oracle_, Value_, Index_>(*ptr, row, std::move(oracle), std::forward<Args_>(args)...);
}

}

#endif
