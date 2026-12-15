#ifndef TATAMI_MATRIX_H
#define TATAMI_MATRIX_H

#include "Extractor.hpp"
#include "Options.hpp"
#include "Oracle.hpp"
#include <algorithm>
#include <numeric>
#include <memory>

/**
 * @file Matrix.hpp
 *
 * @brief Virtual class for a matrix of some numeric type.
 */

namespace tatami {

/**
 * @tparam Index Row/column index type, should be integer.
 *
 * Pointer to a vector, typically containing unique and sorted indices.
 * We use a shared pointer so that we can cheaply re-use the same sequence of indices for multiple `Matrix` objects.
 */
template<typename Index_>
using VectorPtr = std::shared_ptr<const std::vector<Index_> >;

/**
 * @brief Virtual class for a matrix. 
 * 
 * @tparam Value Data value type, should be numeric.
 * @tparam Index Row/column index type, should be integer.
 *
 * Interface for a matrix in the **tatami** library.
 * This declares methods to iterate through the matrix by row or column, extracting data in either dense or sparse form.
 * Check out `DenseMatrix` and `CompressedSparseMatrix` for examples of concrete subclasses.
 *
 * To access the matrix data, the `Matrix` methods first return an instance of an extractor class like `MyopicDenseExtractor`, which can then be used to retrieve the matrix contents.
 * Creation of the extractor depends on a few parameters:
 *
 * - Choice of the "target" dimension.
 *   The "target" dimension is defined as the one that is iterated over/indexed into, while the "non-target" dimension is the other dimension.
 *   For example, if we were iterating row-wise through a matrix, the rows would constitute the target dimension, while the columns would be the non-target dimension.
 *   An element of the target dimension is obtained by indexing into that dimension, e.g., if the rows are the target dimension, then any particular row is an element of the target dimension.
 * - Whether to restrict the non-target dimension (see `tatami::DimensionSelectionType`).
 *   We can choose to extract the full extent of the non-target dimension, a contiguous block, or an indexed subset.
 *   For example, if we were iterating row-wise through a matrix, we might only be interested in a subset of columns.
 * - Whether the order of accesses on the target dimension are known.
 *   If so, we can potentially improve efficiency by supplying an `Oracle` during extractor construction.
 *   For example, if we know we will iterate through the matrix by consecutive rows, we could supply a `ConsecutiveOracle` to allow `Matrix` implementations to optimize for this access pattern.
 * - Whether to obtain the contents for a target dimension element in dense or sparse form.
 *   The dense form is simply a contiguous 1-dimensional array of matrix `Value_`s.
 *   The sparse form is a `SparseRange` describing the structural non-zeros for that dimension element.
 * 
 * `Matrix` subclasses should describe whether they are dense/sparse and if they prefer row or column access.
 * This allows users to choose the best method of extracting data from the matrix.
 */
template <typename Value_, typename Index_>
class Matrix {
public:
    /**
     * @cond
     */
    Matrix() = default;
    Matrix(const Matrix&) = default;
    Matrix& operator=(const Matrix&) = default;
    Matrix(Matrix&&) = default;
    Matrix& operator=(Matrix&&) = default;
    virtual ~Matrix() = default;
    /**
     * @endcond
     */

    /** 
     * Type of data to be returned by getters.
     */
    typedef Value_ value_type;

    /** 
     * Type of index to be returned by the sparse getters.
     */
    typedef Index_ index_type;

    /*******************************
     **** Basic virtual methods ****
     *******************************/
public:
    /**
     * @return Number of rows.
     *
     * It is expected that the number of rows can be represented by a `std::size_t` without overflow, even if `Index_` is of a larger size.
     * This is implied by the fact that `MyopicDenseExtractor::fetch()` and friends accept a pointer for their buffer arguments;
     * the length of the array referenced by these pointers (possibly equal to the number of rows) must fit in a `std::size_t`.
     */
    virtual Index_ nrow() const = 0;

    /**
     * @return Number of columns.
     *
     * It is expected that the number of columns can be represented by a `std::size_t` without overflow, even if `Index_` is of a larger size.
     * This is implied by the fact that `MyopicDenseExtractor::fetch()` and friends accept a pointer for their buffer arguments;
     * the length of the array referenced by these pointers (possibly equal to the number of rows) must fit in a `std::size_t`.
     */
    virtual Index_ ncol() const = 0;

    /**
     * @return Boolean indicating whether this matrix is sparse.
     *
     * This can be used to choose between dense and sparse outputs.
     */
    virtual bool is_sparse() const = 0;

    /**
     * @cond
     */
    [[deprecated("use 'is_sparse()' instead")]]
    bool sparse() const {
        return is_sparse();
    }

    [[deprecated("use 'is_sparse_proportion()' instead")]]
    bool sparse_proportion() const {
        return is_sparse_proportion();
    }
    /**
     * @endcond
     */

    /**
     * @return Approximate proportion of the matrix that is sparse.
     *
     * This is defined as the proportion of matrix elements that lie within sparse submatrices.
     * It is intended for use in `Matrix` representations that consist of combinations of multiple submatrices (e.g., `DelayedBind`),
     * allowing them to derive a suitable value for `is_sparse()` based on whether most of its submatrices are sparse.
     * (A more granular approach would be to report the density of structural non-zero elements, but this may not be known by all representations at construction time.)
     */
    virtual double is_sparse_proportion() const = 0;

    /**
     * @return The preferred dimension for extracting values.
     * If `true`, row-wise extraction is preferred; if `false`, column-wise extraction is preferred.
     */
    virtual bool prefer_rows() const = 0;

    /**
     * The return value of this method is the (approximate) proportion of matrix elements that lie within submatrices that prefer row-level access.
     * It is useful for determining the return value of `prefer_rows()` in combined matrices consisting of both row- and column-preferred submatrices.
     * In such cases, the net preference can be determined based on the combined size of the submatrices for each preference.
     * (A more granular approach would be to report the iteration cost on each dimension, but this is difficult to estimate.)
     *
     * @return Approximate proportion of the matrix that prefers row-level access.
     */
    virtual double prefer_rows_proportion() const = 0;

    /**
     * The return value of this method indicates whether callers should construct an oracle for use in `ExtractorBase::set_oracle()`.
     * If `false`, callers should not bother to pass an oracle as it will be ignored.
     *
     * @param row Row access if `true`, column access otherwise.
     * @return Whether this matrix's `tatami::Extractor` classes make use of oracle predictions for row (if `row = true`) or column access (otherwise).
     */
    virtual bool uses_oracle(bool row) const = 0;

    /******************************
     **** Myopic dense methods ****
     ******************************/
public:
    /**
     * Create an extractor that retrieves the full extent of the non-target dimension in dense form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param opt Options for extraction.
     * @return Object for extracting each row (if `row = true`) or column (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense(
        bool row,
        const Options& opt
    ) const = 0;

    /**
     * Create an extractor that retrieves a contiguous block of the non-target dimension in dense form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param block_start Index of the column (if `row = true`) or row (otherwise) at the start of the block.
     * This should be non-negative and less than the respective number of columns/rows.
     * (For a matrix with zero columns/rows, `block_start` may also be zero.)
     * @param block_length Number of columns (if `row = true`) or rows (otherwise) in the block.
     * This should be non-negative and `block_start + block_length` should be no greater than the number of columns/rows.
     * @param opt Options for extraction.
     * @return Object for extracting a contiguous block from each row (if `row = true`) or column (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense(
        bool row,
        Index_ block_start,
        Index_ block_length,
        const Options& opt
    ) const = 0;

    /**
     * Create an extractor that retrieves an indexed subset of the non-target dimension in dense form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param indices_ptr Pointer to a vector of sorted and unique column indices (if `row = true`) or row indices (otherwise).
     * Each entry should be non-negative and less than the respective number of columns/rows.
     * This should be non-NULL.
     * @param opt Options for extraction.
     * @return Object for extracting an indexed subset from each row (if `row = true`) or column (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense(
        bool row,
        VectorPtr<Index_> indices_ptr,
        const Options& opt
    ) const = 0;

public:
    /**
     * Overload of the myopic `dense(bool, const Options&) const` method with a placeholder for the second argument.
     * This allows templated functions to easily switch between the myopic and oracular methods by replacing the second argument.
     *
     * @param row See `dense(bool, const Options&) const` for details.
     * @param not_oracle A placeholder for the oracle argument in `dense(bool, std::shared_ptr<const Oracle<Index_> >, const Options&) const`.
     * @param opt See `dense(bool, const Options&) const` for details.
     *
     * @return As described for `dense(bool, const Options&) const`. 
     */
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense(
        bool row,
        [[maybe_unused]] std::nullptr_t not_oracle,
        const Options& opt
    ) const {
        return dense(row, opt);
    }

    /**
     * Overload of the myopic `dense(bool, Index_, Index_, const Options&) const` method with a placeholder for the second argument.
     * This allows templated functions to easily switch between the myopic and oracular methods by replacing the second argument.
     *
     * @param row See `dense(bool, Index_, Index_, const Options&) const` for details.
     * @param not_oracle A placeholder for the oracle argument in `dense(bool, std::shared_ptr<const Oracle<Index_> >, Index_, Index_, const Options&) const`.
     * @param block_start See `dense(bool, Index_, Index_, const Options&) const` for details.
     * @param block_length See `dense(bool, Index_, Index_, const Options&) const` for details.
     * @param opt See `dense(bool, Index_, Index_, const Options&) const` for details.
     *
     * @return As described for `dense(bool, Index_, Index_, const Options&) const`. 
     */
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense(
        bool row,
        [[maybe_unused]] std::nullptr_t not_oracle,
        Index_ block_start,
        Index_ block_length,
        const Options& opt
    ) const {
        return dense(row, block_start, block_length, opt);
    }

    /**
     * Overload of the myopic `dense(bool, VectorPtr<Index_>, const Options&) const` method with a placeholder for the second argument.
     * This allows templated functions to easily switch between the myopic and oracular methods by replacing the second argument.
     *
     * @param row See `dense(bool, VectorPtr<Index_>, const Options&) const` for details.
     * @param not_oracle A placeholder for the oracle argument in `dense(bool, std::shared_ptr<const Oracle<Index_> >, VectorPtr<Index_>, const Options&) const`.
     * @param indices_ptr See `dense(bool, VectorPtr<Index_>, const Options&) const` for details.
     * @param opt See `dense(bool, VectorPtr<Index_>, const Options&) const` for details.
     *
     * @return As described for `dense(bool, VectorPtr<Index_>, const Options&) const`. 
     */
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense(
        bool row,
        [[maybe_unused]] std::nullptr_t not_oracle,
        VectorPtr<Index_> indices_ptr,
        const Options& opt
    ) const {
        return dense(row, std::move(indices_ptr), opt);
    }

    /**
     * @cond
     */
public: 
    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(const Options& opt) const {
        return dense(true, opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(Index_ block_start, Index_ block_length, const Options& opt) const {
        return dense(true, block_start, block_length, opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return dense(true, std::move(indices_ptr), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(std::vector<Index_> indices, const Options& opt) const {
        return dense_row(std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(const Options& opt) const {
        return dense(false, opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(Index_ block_start, Index_ block_length, const Options& opt) const {
        return dense(false, block_start, block_length, opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return dense(false, std::move(indices_ptr), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(std::vector<Index_> indices, const Options& opt) const {
        return dense_column(std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    // ==== Default option overloads ====
    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row() const {
        return dense_row(Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(Index_ block_start, Index_ block_length) const {
        return dense_row(block_start, block_length, Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(VectorPtr<Index_> indices_ptr) const {
        return dense_row(std::move(indices_ptr), Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_row(std::vector<Index_> indices) const {
        return dense_row(std::move(indices), Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column() const {
        return dense_column(Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(Index_ block_start, Index_ block_length) const {
        return dense_column(block_start, block_length, Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(VectorPtr<Index_> indices_ptr) const {
        return dense_column(std::move(indices_ptr), Options()); 
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<MyopicDenseExtractor<Value_, Index_> > dense_column(std::vector<Index_> indices) const {
        return dense_column(std::move(indices), Options()); 
    }
    /**
     * @endcond
     */

    /******************************
     **** Myopic sparse access ****
     ******************************/
public:
    /**
     * Create an extractor that retrieves the full extent of the non-target dimension in sparse form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param opt Options for extraction.
     * @return Object for extracting each row (if `row = true`) or columns (otherwise) in sparse form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse(
        bool row,
        const Options& opt
    ) const = 0;

    /**
     * Create an extractor that retrieves a contiguous block of the non-target dimension in sparse form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param block_start Index of the column (if `row = true`) or row (otherwise) at the start of the block.
     * This should be non-negative and less than the respective number of columns/rows.
     * (For a matrix with zero columns/rows, `block_start` may also be zero.)
     * @param block_length Number of columns (if `row = true`) or rows (otherwise) in the block.
     * This should be non-negative and `block_start + block_length` should be no greater than the number of columns/rows.
     * @param opt Options for extraction.
     * @return Object for extracting a contiguous block from each row (if `row = true`) or column (otherwise) in sparse form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse(
        bool row,
        Index_ block_start,
        Index_ block_length,
        const Options& opt
    ) const = 0;

    /**
     * Create an extractor that retrieves an indexed subset of the non-target dimension in sparse form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param indices_ptr Pointer to a vector of sorted and unique column indices (if `row = true`) or row indices (otherwise).
     * Each entry should be non-negative and less than the respective number of columns/rows.
     * This should be non-NULL.
     * @param opt Options for extraction.
     * @return Object for extracting an indexed subset from each row (if `row = true`) or column (otherwise) in sparse form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse(
        bool row,
        VectorPtr<Index_> indices_ptr,
        const Options& opt
    ) const = 0;

public:
    /**
     * Overload of the myopic `sparse(bool, const Options&) const` method with a placeholder for the second argument.
     * This allows templated functions to easily switch between the myopic and oracular methods by replacing the second argument.
     *
     * @param row See `sparse(bool, const Options&) const` for details.
     * @param not_oracle A placeholder for the oracle argument in `sparse(bool, std::shared_ptr<const Oracle<Index_> >, const Options&) const`.
     * @param opt See `sparse(bool, const Options&) const` for details.
     *
     * @return As described for `sparse(bool, const Options&) const`. 
     */
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse(
        bool row,
        [[maybe_unused]] std::nullptr_t not_oracle,
        const Options& opt
    ) const {
        return sparse(row, opt);
    }

    /**
     * Overload of the myopic `sparse(bool, Index_, Index_, const Options&) const` method with a placeholder for the second argument.
     * This allows templated functions to easily switch between the myopic and oracular methods by replacing the second argument.
     *
     * @param row See `sparse(bool, Index_, Index_, const Options&) const` for details.
     * @param not_oracle A placeholder for the oracle argument in `sparse(bool, std::shared_ptr<const Oracle<Index_> >, Index_, Index_, const Options&) const`.
     * @param block_start See `sparse(bool, Index_, Index_, const Options&) const` for details.
     * @param block_length See `sparse(bool, Index_, Index_, const Options&) const` for details.
     * @param opt See `sparse(bool, Index_, Index_, const Options&) const` for details.
     *
     * @return As described for `sparse(bool, Index_, Index_, const Options&) const`. 
     */
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse(
        bool row,
        [[maybe_unused]] std::nullptr_t not_oracle,
        Index_ block_start,
        Index_ block_length,
        const Options& opt
    ) const {
        return sparse(row, block_start, block_length, opt);
    }

    /**
     * Overload of the myopic `sparse(bool, VectorPtr<Index_>, const Options&) const` method with a placeholder for the second argument.
     * This allows templated functions to easily switch between the myopic and oracular methods by replacing the second argument.
     *
     * @param row See `sparse(bool, VectorPtr<Index_>, const Options&) const` for details.
     * @param not_oracle A placeholder for the oracle argument in `sparse(bool, std::shared_ptr<const Oracle<Index_> >, VectorPtr<Index_>, const Options&) const`.
     * @param indices_ptr See `sparse(bool, VectorPtr<Index_>, const Options&) const` for details.
     * @param opt See `sparse(bool, VectorPtr<Index_>, const Options&) const` for details.
     *
     * @return As described for `sparse(bool, VectorPtr<Index_>, const Options&) const`. 
     */
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse(
        bool row,
        [[maybe_unused]] std::nullptr_t not_oracle,
        VectorPtr<Index_> indices_ptr,
        const Options& opt
    ) const {
        return sparse(row, std::move(indices_ptr), opt);
    }

    /**
     * @cond
     */
public:
    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(const Options& opt) const {
        return sparse(true, opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(Index_ block_start, Index_ block_length, const Options& opt) const {
        return sparse(true, block_start, block_length, opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return sparse(true, std::move(indices_ptr), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(std::vector<Index_> indices, const Options& opt) const {
        return sparse_row(std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(const Options& opt) const {
        return sparse(false, opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(Index_ block_start, Index_ block_length, const Options& opt) const {
        return sparse(false, block_start, block_length, opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return sparse(false, std::move(indices_ptr), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(std::vector<Index_> indices, const Options& opt) const {
        return sparse_column(std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    // ==== Default option overloads ====
    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row() const {
        return sparse_row(Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(Index_ block_start, Index_ block_length) const {
        return sparse_row(block_start, block_length, Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(VectorPtr<Index_> indices_ptr) const {
        return sparse_row(std::move(indices_ptr), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_row(std::vector<Index_> indices) const {
        return sparse_row(std::move(indices), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column() const {
        return sparse_column(Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(Index_ block_start, Index_ block_length) const {
        return sparse_column(block_start, block_length, Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(VectorPtr<Index_> indices_ptr) const {
        return sparse_column(std::move(indices_ptr), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<MyopicSparseExtractor<Value_, Index_> > sparse_column(std::vector<Index_> indices) const {
        return sparse_column(std::move(indices), Options());
    }
    /**
     * @endcond
     */

    /*******************************
     **** Oracular dense access ****
     *******************************/
public:
    /**
     * Create an oracle-aware extractor that retrieves the full extent of the non-target dimension in dense form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param oracle An oracle supplying predictions of the next requested row (if `row = true`) or column (otherwise).
     * @param opt Options for extraction.
     * @return Object for extracting each row (if `row = true)` or columns (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense(
        bool row,
        std::shared_ptr<const Oracle<Index_> > oracle,
        const Options& opt
    ) const = 0;

    /**
     * Create an oracle-aware extractor that retrieves a contiguous block of the non-target dimension in dense form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param oracle An oracle supplying predictions of the next requested row (if `row = true`) or column (otherwise).
     * @param block_start Index of the column (if `row = true`) or row (otherwise) at the start of the block.
     * This should be non-negative and less than the respective number of columns/rows.
     * (For a matrix with zero columns/rows, `block_start` may also be zero.)
     * @param block_length Number of columns (if `row = true`) or rows (otherwise) in the block.
     * This should be non-negative and `block_start + block_length` should be no greater than the number of columns/rows.
     * @param opt Options for extraction.
     * @return Object for extracting a contiguous block from each row (if `row = true`) or column (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense(
        bool row,
        std::shared_ptr<const Oracle<Index_> > oracle,
        Index_ block_start,
        Index_ block_length,
        const Options& opt
    ) const = 0;

    /**
     * Create an oracle-aware extractor that retrieves an indexed subset of the non-target dimension in dense form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param oracle An oracle supplying predictions of the next requested row (if `row = true`) or column (otherwise).
     * @param indices_ptr Pointer to a vector of sorted and unique column indices (if `row = true`) or row indices (otherwise).
     * Each entry should be non-negative and less than the respective number of columns/rows.
     * This should not be NULL.
     * @param opt Options for extraction.
     * @return Object for extracting an indexed subset from each row (if `row = true`) or column (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense(
        bool row,
        std::shared_ptr<const Oracle<Index_> > oracle,
        VectorPtr<Index_> indices_ptr,
        const Options& opt
    ) const = 0;

    /**
     * @cond
     */
public:
    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, const Options& opt) const {
        return dense(true, std::move(oracle), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length, const Options& opt) const {
        return dense(true, std::move(oracle), block_start, block_length, opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return dense(true, std::move(oracle), std::move(indices_ptr), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices, const Options& opt) const {
        return dense_row(std::move(oracle), std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    } 

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, const Options& opt) const {
        return dense(false, std::move(oracle), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length, const Options& opt) const {
        return dense(false, std::move(oracle), block_start, block_length, opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return dense(false, std::move(oracle), std::move(indices_ptr), opt);
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices, const Options& opt) const {
        return dense_column(std::move(oracle), std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    // ==== Default option overloads ====
    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle) const {
        return dense_row(std::move(oracle), Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length) const {
        return dense_row(std::move(oracle), block_start, block_length, Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr) const {
        return dense_row(std::move(oracle), std::move(indices_ptr), Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_row(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices) const {
        return dense_row(std::move(oracle), std::move(indices), Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle) const {
        return dense_column(std::move(oracle), Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length) const {
        return dense_column(std::move(oracle), block_start, block_length, Options());
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr) const {
        return dense_column(std::move(oracle), std::move(indices_ptr), Options()); 
    }

    [[deprecated("use 'dense()' instead")]]
    std::unique_ptr<OracularDenseExtractor<Value_, Index_> > dense_column(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices) const {
        return dense_column(std::move(oracle), std::move(indices), Options()); 
    }
    /**
     * @endcond
     */

    /*********************************
     **** Oracular sparse methods ****
     *********************************/
public:
    /**
     * Create an oracle-aware extractor that retrieves the full extent of the non-target dimension in sparse form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param oracle An oracle supplying predictions of the next requested row (if `row = true`) or column (otherwise).
     * @param opt Options for extraction.
     * @return Object for extracting each row (if `row = true)` or columns (otherwise) in sparse form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse(
        bool row,
        std::shared_ptr<const Oracle<Index_> > oracle,
        const Options& opt
    ) const = 0;

    /**
     * Create an oracle-aware extractor that retrieves a contiguous block of the non-target dimension in sparse form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param oracle An oracle supplying predictions of the next requested row (if `row = true`) or column (otherwise).
     * @param block_start Index of the column (if `row = true`) or row (otherwise) at the start of the block.
     * This should be non-negative and less than the respective number of columns/rows.
     * (For a matrix with zero columns/rows, `block_start` may also be zero.)
     * @param block_length Number of columns (if `row = true`) or rows (otherwise) in the block.
     * This should be non-negative and `block_start + block_length` should be no greater than the number of columns/rows.
     * @param opt Options for extraction.
     * @return Object for extracting a contiguous block from each row (if `row = true`) or column (otherwise) in dense form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse(
        bool row,
        std::shared_ptr<const Oracle<Index_> > oracle,
        Index_ block_start,
        Index_ block_length,
        const Options& opt
    ) const = 0;

    /**
     * Create an oracle-aware extractor that retrieves an indexed subset of the non-target dimension in sparse form.
     * @param row Whether to create a row-wise extractor, i.e., the rows are the target dimension.
     * @param oracle An oracle supplying predictions of the next requested row (if `row = true`) or column (otherwise).
     * @param indices_ptr Pointer to a vector of sorted and unique column indices (if `row = true`) or row indices (otherwise).
     * Each entry should be non-negative and less than the respective number of columns/rows.
     * This should not be NULL.
     * @param opt Options for extraction.
     * @return Object for extracting an indexed subset from each row (if `row = true`) or column (otherwise) in sparse form.
     * This should not outlive the parent `Matrix` from which it was created.
     */
    virtual std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse(
        bool row,
        std::shared_ptr<const Oracle<Index_> > oracle,
        VectorPtr<Index_> indices_ptr,
        const Options& opt
    ) const = 0;

    /**
     * @cond
     */
public:
    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, const Options& opt) const {
        return sparse(true, std::move(oracle), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length, const Options& opt) const {
        return sparse(true, std::move(oracle), block_start, block_length, opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return sparse(true, std::move(oracle), std::move(indices_ptr), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices, const Options& opt) const {
        return sparse_row(std::move(oracle), std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, const Options& opt) const {
        return sparse(false, std::move(oracle), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length, const Options& opt) const {
        return sparse(false, std::move(oracle), block_start, block_length, opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr, const Options& opt) const {
        return sparse(false, std::move(oracle), std::move(indices_ptr), opt);
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices, const Options& opt) const {
        return sparse_column(std::move(oracle), std::make_shared<std::vector<Index_> >(std::move(indices)), opt);
    }

    // ==== Default option overloads ====
    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle) const {
        return sparse_row(std::move(oracle), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length) const {
        return sparse_row(std::move(oracle), block_start, block_length, Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr) const {
        return sparse_row(std::move(oracle), std::move(indices_ptr), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_row(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices) const {
        return sparse_row(std::move(oracle), std::move(indices), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle) const {
        return sparse_column(std::move(oracle), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, Index_ block_start, Index_ block_length) const {
        return sparse_column(std::move(oracle), block_start, block_length, Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, VectorPtr<Index_> indices_ptr) const {
        return sparse_column(std::move(oracle), std::move(indices_ptr), Options());
    }

    [[deprecated("use 'sparse()' instead")]]
    std::unique_ptr<OracularSparseExtractor<Value_, Index_> > sparse_column(std::shared_ptr<const Oracle<Index_> > oracle, std::vector<Index_> indices) const {
        return sparse_column(std::move(oracle), std::move(indices), Options());
    }
    /**
     * @endcond
     */
};

/**
 * A convenient shorthand for the most common use case of double-precision matrices.
 */
using NumericMatrix = Matrix<double, int>;

}

#endif
