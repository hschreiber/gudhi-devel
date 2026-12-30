/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       David Loiseaux
 *
 *    Copyright (C) 2023 Inria
 *
 *    Modification(s):
 *      - 2025/04 Hannah Schreiber: Reorganization + documentation.
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file Slicer.h
 * @author David Loiseaux
 * @brief Contains the @ref Gudhi::multi_persistence::Slicer class.
 */

#ifndef GUDHI_MP_SLICER_H_INCLUDED
#define GUDHI_MP_SLICER_H_INCLUDED

#include <algorithm>
#include <array>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>  //std::move
#include <vector>
#include <ostream>

#ifdef GUDHI_USE_TBB
#include <oneapi/tbb/parallel_for.h>
#endif

#include <gudhi/Debug_utils.h>
#include <gudhi/serialization_utils.h>
#include <gudhi/Multi_filtration/multi_filtration_utils.h>
#include <gudhi/Multi_persistence/Slicer_complex_backend.h>
#include <gudhi/Multi_persistence/Slicer_persistence_backend.h>
#include <gudhi/Multi_persistence/Line.h>
#include <gudhi/persistence_interval.h>
#include <gudhi/slicer_helpers.h>

namespace Gudhi {
namespace multi_persistence {

/**
 * @class Slicer Slicer.h gudhi/Slicer.h
 * @ingroup multi_persistence
 *
 * @brief Class encoding a filtered complex, presentation or resolution, inducing a multiparameter persistence module
 * with:
 * (1) a complex / presentation matrix / resolution matrix
 * (2) a filtration (indexed by the complex) for each generator of (1), and
 * (3) tools to compute 1-dimensional slices of the induced multi-parameter persistence module.
 *
 * The slicer only owns the current slice. The complex and the persistence backend are referred to by pointer and
 * have to outlive it. Copies of a slicer share both of them. To work with an independent persistence computation, for
 * example in parallel, clone the backend and give the clone to the copy:
 * @code
 * auto backend = slicer.get_persistence_algorithm()->clone();  // has to outlive the copy
 * Slicer copy(slicer);
 * copy.set_persistence_algorithm(backend.get());
 * @endcode
 *
 * TODO: more details
 *
 * @tparam MultiFiltrationValue Filtration value type of the complex.
 */
template <class MultiFiltrationValue>
class Slicer {
 public:
  using Filtration_value = MultiFiltrationValue;              /**< Filtration value type. */
  using value_type = typename MultiFiltrationValue::value_type; /**< Numerical filtration value element type. */
  using T = value_type;
  using Complex = Slicer_complex_backend<Filtration_value>;   /**< Complex interface. */
  using Persistence = Slicer_persistence_backend<T>; /**< Persistence backend interface. */
  using Index = typename Persistence::Index;         /**< Complex index type. */
  using Dimension = typename Persistence::Dimension; /**< Dimension type. */
  using Map = typename Persistence::Map;             /**< Permutation map for filtration order. */
  using Cycle = std::vector<Index>;                  /**< Cycle type. */
  template <typename Value = value_type>
  using Bar = Gudhi::persistence_matrix::Persistence_interval<Dimension, Value>;        /**< Bar type. */
  /**
   * @brief Barcode type. A vector of @ref Bar, a tuple like structure containing birth, death and dimension of a bar.
   */
  template <typename Value = value_type>
  using Barcode = std::vector<Bar<Value>>;
  /**
   * @brief Flat barcode type. All bars are represented by a birth and a death value stored in arrays of size 2.
   */
  template <typename Value = value_type>
  using Flat_barcode = std::vector<std::array<Value, 2>>;
  /**
   * @brief Barcode ordered by dimension type. A vector which has at index \f$ d \f$ the @ref Barcode of dimension
   * \f$ d \f$.
   */
  template <typename Value = value_type>
  using Multi_dimensional_barcode = std::vector<Barcode<Value>>;
  /**
   * @brief Flat barcode ordered by dimension type. A vector which has at index \f$ d \f$ the @ref Flat_barcode of
   * dimension \f$ d \f$.
   */
  template <typename Value = value_type>
  using Multi_dimensional_flat_barcode = std::vector<Flat_barcode<Value>>;

  // CONSTRUCTORS

  /**
   * @brief Default constructor. Constructs an non-initialized slicer.
   */
  Slicer() : complex_(nullptr), persistence_(nullptr), slice_() {}

  /**
   * @brief Constructs a slicer on the given complex, using the given backend for persistence computations. None of
   * them is copied or owned: they have to outlive the slicer. The current slice is not initialized to a default value,
   * it can be set with @ref set_slice or @ref push_to.
   *
   * The backend is not reset: if it was already used, call @ref initialize_persistence_computation before reading
   * any result.
   *
   * It is recommended to use a complex which is ordered by dimension for better performance.
   */
  Slicer(const Slicer_complex_backend<MultiFiltrationValue>* complex,
         Slicer_persistence_backend<typename MultiFiltrationValue::value_type>* persistence)
      : complex_(complex), persistence_(persistence), slice_(complex->get_number_of_cycle_generators()) {}

  /** @brief Copies the slice. The complex and the persistence backend are shared. */
  Slicer(const Slicer&) = default;
  Slicer(Slicer&&) noexcept = default;
  Slicer& operator=(const Slicer&) = default;
  Slicer& operator=(Slicer&&) noexcept = default;
  ~Slicer() = default;

  /**
   * @brief Returns the number of generators in the stored module.
   */
  Index get_number_of_cycle_generators() const { return complex_->get_number_of_cycle_generators(); }

  /**
   * @brief Returns the number of parameters of the stored filtration. If the module is empty, the number returned is 0.
   */
  Index get_number_of_parameters() const { return complex_->num_parameters(); }

  /**
   * @brief Returns the underlying complex.
   */
  const Complex* get_filtered_complex() const { return complex_; }

  /**
   * @brief Returns a const reference to the current permutation map, indicating in which order are the generators
   * with respect to the current slice (i.e., \$f order[i] \$f corresponds to the index in the complex of the
   * \$f i^{th} \$f generator in the filtration represented by the slice). It will be initialized with
   * @ref initialize_persistence_computation.
   *
   * If `ignoreInf` was true when calling @ref initialize_persistence_computation, indices of generators at infinity
   * are not stored in the container. That means that the size can be smaller than what
   * @ref get_number_of_cycle_generators returns.
   */
  const Map& get_current_order() const {
    static const Map empty;
    return persistence_ == nullptr ? empty : persistence_->get_current_order();
  }

  /**
   * @brief Returns a const reference to the current slice. It can be initialized or updated with @ref set_slice
   * and @ref push_to.
   */
  const std::vector<value_type>& get_slice() const { return slice_; }

  /**
   * @brief Returns a reference to the current slice. It can also be initialized or updated with @ref set_slice
   * and @ref push_to.
   */
  std::vector<value_type>& get_slice() { return slice_; }

  /**
   * @brief Returns a const reference to the class computing the persistence of the current slice. It will be
   * initialized with @ref initialize_persistence_computation.
   */
  Persistence* get_persistence_algorithm() const { return persistence_; }

  /**
   * @brief Changes the persistence backend. It is not owned by the slicer and is not reset.
   */
  void set_persistence_algorithm(Persistence* persistence) { persistence_ = persistence; }


  /**
   * @brief Sets the current slice, that is the 1-parameter filtration values associated to each generator on that line.
   * The value at \$f slice[i] \$f has to corresponds to the value for the generator at index \$f i \$f.
   * One can also sets the slice directly from the line with @ref push_to.
   *
   * @tparam Array Container with a begin() and end() method and whose element can be converted into `T`.
   */
  template <class Array = std::initializer_list<value_type>>
  void set_slice(const Array& slice) {
    GUDHI_CHECK(slice.size() == complex_->get_number_of_cycle_generators(),
                std::invalid_argument("Slice should have the same size than the number of generators in the complex."));

    // just in case slice_ was empty before, otherwise should already be of the right size and not reallocate.
    slice_.resize(slice.size());
    std::copy(slice.begin(), slice.end(), slice_.begin());
  }

  /**
   * @brief Sets the current slice by computing the 1-parameter filtration values fo each generator on the given line.
   *
   * @tparam Line_like Any type convertible to a @ref Line class. Default value: `std::initializer_list<T>`.
   */
  template <class Line_like = std::initializer_list<value_type>>
  void push_to(const Line_like& line) {
    push_to(Line<typename Line_like::value_type>(line));
  }

  /**
   * @brief Sets the current slice by computing the 1-parameter filtration values fo each generator on the given line.
   *
   * @tparam U Template parameter of the given line.
   */
  template <class U>
  void push_to(const Line<U>& line) {
    const auto& filtrationValues = complex_->get_filtration_values();
    slice_.resize(filtrationValues.size());
#ifdef GUDHI_USE_TBB
    tbb::parallel_for(std::size_t(0), filtrationValues.size(), [&](std::size_t i) {
      slice_[i] = line.template compute_forward_intersection<value_type>(filtrationValues[i]);
    });
#else
    for (std::size_t i = 0; i < filtrationValues.size(); ++i) {
      slice_[i] = line.template compute_forward_intersection<value_type>(filtrationValues[i]);
    }
#endif
  }

  /**
   * @brief Returns true if and only if @ref initialize_persistence_computation was properly called.
   */
  [[nodiscard]] bool persistence_computation_is_initialized() const { return persistence_ != nullptr && persistence_->is_initialized_on(complex_); }

  /**
   * @brief Initializes the persistence computation of the current slice. If the slice was not set properly as
   * a valid 1-dimensional filtration, the behaviour is undefined.
   *
   * @param ignoreInf If true, all cells at infinity filtration values are ignored for the initialization, resulting
   * potentially in less storage use and better performance. But note that this parameter can be potentially ignored
   * if the update method of the template parameter @ref PersistenceAlgorithm does not permit this feature.
   * Default value: false.
   */
  void initialize_persistence_computation(bool ignoreInf = false) {
    persistence_->initialize(*complex_, slice_, ignoreInf);
  }

  /**
   * @brief Updates the persistence barcode with the new slice. If @ref PersistenceAlgorithm is
   * @ref Persistence_interface_vineyard "": will update everything necessary for the barcode without re-computing
   * everything from scratch (contrary to @ref initialize_persistence_computation). Furthermore, it guarantees that
   * the new barcode will "matches" the precedent one. TODO: explain exactly what it means and how to do the matching.
   * For other @ref PersistenceAlgorithm "": more or less equivalent to @ref initialize_persistence_computation.
   *
   * @pre @ref initialize_persistence_computation has to be called at least once before.
   *
   * @param ignoreInf If true, all cells at infinity filtration values are ignored in the filtration, resulting
   * potentially in less storage use and better performance. But note that this parameter can be potentially ignored
   * if the update method of the template parameter `PersistenceAlgorithm` does not permit this feature.
   * Default value: false.
   */
  void update_persistence_computation(bool ignoreInf = false) { persistence_->update(slice_, ignoreInf); }

  /**
   * @brief Returns the barcode of the current slice. The barcode format will change depending on the template values.
   *
   * @pre @ref initialize_persistence_computation has to be called at some point before.
   *
   * @tparam byDim If true, the barcode is returned as @ref Multi_dimensional_barcode, otherwise as @ref Barcode.
   * @tparam Value Type of the birth and death values.
   * @tparam idx If false, the usual barcode is returned. Otherwise, replaces the filtration values of the bars with
   * the IDs of the cells generating the birth or death.
   * @param maxDim Maximal dimension to be included in the barcode. If negative, all dimensions are included.
   * Default value: -1.
   */
  template <bool byDim = true, typename Value = value_type, bool idx = false>
  std::conditional_t<byDim, Multi_dimensional_barcode<Value>, Barcode<Value>> get_barcode(int maxDim = -1) {
    if (maxDim < 0) maxDim = complex_->get_max_dimension();
    if constexpr (byDim) {
      return _get_barcode_by_dim<idx, Value>(maxDim);
    } else {
      return _get_barcode<idx, Value>(maxDim);
    }
  }

  /**
   * @brief Returns the barcode of the current slice. The barcode format will change depending on the template values.
   *
   * @pre @ref initialize_persistence_computation has to be called at some point before.
   *
   * @tparam byDim If true, the barcode is returned as @ref Multi_dimensional_flat_barcode, otherwise as
   * @ref Flat_barcode.
   * @tparam Value Type of the birth and death values.
   * @tparam idx If false, the usual barcode is returned. Otherwise, replaces the filtration values of the bars with
   * the IDs of the cells generating the birth or death.
   * @param maxDim Maximal dimension to be included in the barcode. If negative, all dimensions are included.
   * Default value: -1.
   */
  template <bool byDim = false, typename Value = value_type, bool idx = false>
  std::conditional_t<byDim, Multi_dimensional_flat_barcode<Value>, Flat_barcode<Value>> get_flat_barcode(
      int maxDim = -1) {
    if (maxDim < 0) maxDim = complex_->get_max_dimension();
    if constexpr (byDim) {
      return _get_flat_barcode_by_dim<idx, Value>(maxDim);
    } else {
      return _get_flat_barcode<idx, Value>(maxDim);
    }
  }

  /**
   * @brief Returns the representative cycles of the current slice. All cycles of dimension \f$ d \f$ are stored at
   * index \f$ d \f$ of the returned vector. A cycle is represented by a vector of boundary indices. That is, the index
   * \f$ i \f$ in a cycle represents the cell which boundary can be retrieved by @ref get_boundary "get_boundary(i)".
   * The cycles are stored in the same order than the bars are in the multi-dimensional barcode.
   *
   * Only available if PersistenceAlgorithm::has_rep_cycles is true.
   *
   * @pre @ref initialize_persistence_computation has to be called at least once before.
   *
   * @param update If true, updates the stored representative cycles, otherwise just returns the container in its
   * current state. So should be true at least the first time the method is used. Default: true.
   */
  std::vector<std::vector<Cycle>> get_representative_cycles(bool update = true) {
    _check_representative_cycles_support();

    const auto& dimensions = complex_->get_dimensions();
    // to trigger global update which is faster with parallelization
    auto cycleKeys = persistence_->get_all_representative_cycles(update);
    auto numCycles = cycleKeys.size();
    std::vector<std::vector<Cycle>> out(complex_->get_max_dimension() + 1);
    for (auto& cyclesDim : out) cyclesDim.reserve(numCycles);
    // to ensure same order than for barcode by dim
    for (Index i = 0; i < numCycles; ++i) {
      auto cycle = persistence_->get_representative_cycle(i, false);
      GUDHI_CHECK(!cycle.empty(), std::runtime_error("A cycle should not be empty..."));
      // assumes cycle to be never empty & all faces have same dimension
      out[dimensions[cycle[0]]].push_back({cycle.begin(), cycle.end()});
    }
    return out;
  }

  /**
   * @brief Returns the representative cycles of given dimension of the current slice. A cycle is represented by a
   * vector of boundary indices. That is, the index \f$ i \f$ in a cycle represents the cell which boundary can be
   * retrieved by @ref get_boundary "get_boundary(i)". The cycles are stored in the same order than the bars are in
   * the multi-dimensional barcode.
   *
   * Only available if PersistenceAlgorithm::has_rep_cycles is true.
   *
   * @pre @ref initialize_persistence_computation has to be called at least once before.
   *
   * @param dimension Dimension of the cycles.
   * @param update If true, updates the stored representative cycles, otherwise just returns the container in its
   * current state. So should be true at least the first time the method is used. Default: true.
   */
  std::vector<Cycle> get_representative_cycles_in_dim(Dimension dimension, bool update = true) {
    _check_representative_cycles_support();

    GUDHI_CHECK(dimension >= 0, std::invalid_argument("Given dimension is not valid."));

    // to trigger global update which is faster with parallelization
    auto cycleKeys = persistence_->get_all_representative_cycles(update, dimension);
    std::vector<Cycle> out(cycleKeys.size());
    Index i = 0;
    Index curr = 0;
    // to ensure same order than for barcode by dim
    for (const auto& bar : persistence_->get_barcode()) {
      if (bar.dim == dimension) {
        auto cycle = persistence_->get_representative_cycle(i, false);
        out[curr].assign(cycle.begin(), cycle.end());
        ++curr;
      }
      ++i;
    }
    return out;
  }

  /**
   * @brief Returns the longest living representative cycles of the current slice in the given dimension. A cycle is
   * represented by a vector of boundary indices. That is, the index \f$ i \f$ in a cycle represents the cell which
   * boundary can be retrieved by @ref get_boundary "get_boundary(i)". If no cycle existed at given dimension, the
   * returned cycle will be empty.
   *
   * Only available if PersistenceAlgorithm::has_rep_cycles is true.
   *
   * @pre @ref initialize_persistence_computation has to be called at least once before.
   *
   * @param dim Dimension of the cycle. Default: 1.
   * @param update If true, updates the representative cycle before returning it, otherwise just returns the cycle
   * in its current state. So should be true at least the first time the method is used. Default: true.
   */
  Cycle get_most_persistent_cycle(Dimension dim = 1, bool update = true) {
    _check_representative_cycles_support();

    auto barcodeIndices = persistence_->get_barcode();

    Index maxIndex = -1;
    Index maxBirth = std::numeric_limits<Index>::max();
    value_type maxLength = 0;
    Index i = 0;
    for (const auto& bar : barcodeIndices) {
      if (bar.dim == dim) {
        if (bar.death == nullDeath_) {
          if (maxBirth > bar.birth) {
            maxBirth = bar.birth;
            maxIndex = i;
            maxLength = Gudhi::multi_filtration::detail::MF_T_inf<value_type>;
          }
        } else {
          value_type length = std::abs(slice_[bar.death] - slice_[bar.birth]);
          if (maxLength < length) {
            maxLength = length;
            maxIndex = i;
          }
        }
      }
      ++i;
    }

    if (maxIndex == static_cast<Index>(-1)) return {};

    auto cycle = persistence_->get_representative_cycle(maxIndex, update);
    return {cycle.begin(), cycle.end()};
  }

  /**
   * @brief Returns the `n` longest living representative cycles of the current slice in the given dimension. A cycle is
   * represented by a vector of boundary indices. That is, the index \f$ i \f$ in a cycle represents the cell which
   * boundary can be retrieved by @ref get_boundary "get_boundary(i)". If no cycle existed at given dimension, the
   * returned container will be empty. The cycles are ordered by bar length in decreasing order.
   *
   * Only available if PersistenceAlgorithm::has_rep_cycles is true.
   *
   * @pre @ref initialize_persistence_computation has to be called at least once before.
   *
   * @param dim Dimension of the cycle. Default: 1.
   * @param n Number of cycles to return. If 0, no cycle is returned. If higher than the number of available cycles,
   * it is set down to this number and all cycles are returned. Default: 1.
   * @param update If true, updates the representative cycles before returning them, otherwise just returns the cycles
   * in their current state. So should be true at least the first time the method is used. Default: true.
   */
  std::vector<Cycle> get_n_most_persistent_cycles(Dimension dim = 1, Index n = 1, bool update = true) {
    _check_representative_cycles_support();

    if (n < 1) return {};
    if (n == 1) {
      auto cycle = get_most_persistent_cycle(dim, update);
      if (cycle.empty()) return {};
      return {std::move(cycle)};
    }

    auto barcodeIndices = persistence_->get_barcode();

    Index numberOfBars = 0;
    for (const auto& bar : barcodeIndices) {
      if (bar.dim == dim) {
        ++numberOfBars;
      }
    }

    if (numberOfBars < 1) return {};
    if (numberOfBars == 1) {
      Index i = 0;
      for (const auto& bar : barcodeIndices) {
        if (bar.dim == dim) {
          auto cycle = persistence_->get_representative_cycle(i, update);
          return {cycle.begin(), cycle.end()};
        }
        ++i;
      }
    }

    n = std::min(n, numberOfBars);

    // max s.t. you can substract from it and differentiate essential cycles
    const value_type inf = std::numeric_limits<value_type>::max();
#ifdef GUDHI_USE_TBB
    std::vector<value_type> lengths(barcodeIndices.size(),
                                    std::numeric_limits<value_type>::lowest());  // negative should be sufficient
    tbb::parallel_for(static_cast<Index>(0), static_cast<Index>(barcodeIndices.size()), [&](Index i) {
      const auto& bar = barcodeIndices[i];
      if (bar.dim == dim) {
        lengths[i] = std::abs((bar.death == nullDeath_ ? inf : slice_[bar.death]) - slice_[bar.birth]);
      }
    });
#else
    // Not so clear if numberOfBars is really small enough compared to barcodeIndices.size() to be worth it here
    std::vector<Index> barcodeIdx(numberOfBars);
    std::vector<T> lengths(numberOfBars);
    Index i = 0;
    Index curr = 0;
    for (const auto& bar : barcodeIndices) {
      if (bar.dim == dim) {
        lengths[curr] = std::abs((bar.death == nullDeath_ ? inf : slice_[bar.death]) - slice_[bar.birth]);
        barcodeIdx[curr] = i;
        ++curr;
      }
      ++i;
    }
#endif

    std::vector<Index> lengthIdx(lengths.size());
    std::iota(lengthIdx.begin(), lengthIdx.end(), 0);
    auto cmp = [&lengths](Index a, Index b) { return lengths[a] > lengths[b]; };
    // puts the n largest elements in front (unordered)
    std::nth_element(lengthIdx.begin(), lengthIdx.begin() + n, lengthIdx.end(), cmp);

    // to sort cycles. Useful?
    std::sort(lengthIdx.begin(), lengthIdx.begin() + n, cmp);

    std::vector<Cycle> cycles(n);
    for (Index i = 0; i < n; ++i) {
#ifdef GUDHI_USE_TBB
      // when update is true, this method cannot be parallelized... But n should be relatively small anyway.
      auto cycle = persistence_->get_representative_cycle(lengthIdx[i], update);
#else
      auto cycle = persistence_->get_representative_cycle(barcodeIdx[lengthIdx[i]], update);
#endif
      cycles[i] = {cycle.begin(), cycle.end()};
    }
    return cycles;
  }

  /**
   * @brief Outstream operator.
   */
  friend std::ostream& operator<<(std::ostream& stream, const Slicer& slicer) {
    stream << "-------------------- Slicer \n";

    stream << "--- Filtered complex \n";
    if (slicer.complex_ != nullptr) stream << *slicer.complex_;
    else stream << "uninitialized\n";

    stream << "--- Order \n";
    stream << "{";
    for (const auto& idx : slicer.get_current_order()) stream << idx << ", ";
    stream << "}" << '\n';

    stream << "--- Current slice filtration\n";
    stream << "{";
    for (const auto& val : slicer.slice_) stream << val << ", ";
    if (!slicer.slice_.empty()) stream << "\b" << "\b";
    stream << "}" << '\n';

    // stream << "--- PersBackend \n";
    // stream << slicer.persistence_;

    return stream;
  }

  /**
   * @brief Equality operator. Tests only equality of the underlying complexes.
   */
  friend bool operator==(const Slicer& a, const Slicer& b) {
    return a.complex_ == b.complex_ ||
           (a.complex_ != nullptr && b.complex_ != nullptr && a.complex_->is_equal(*b.complex_));
  }

 private:
  static constexpr Index nullDeath_ = Persistence::Bar::inf;

  Complex const* complex_;    /**< Complex, not owned. */
  Persistence* persistence_;  /**< Class for persistence computations, not owned. */
  std::vector<value_type> slice_;

  void _check_representative_cycles_support() const {
    if (!persistence_->supports_representative_cycles())
      throw std::logic_error("Representative cycles are not enabled by the chosen persistence backend.");
  }

  template <bool idx, class Interval, typename Value>
  void _retrieve_interval(const Interval& bar, Dimension& dim, Value& birth, Value& death) {
    const Value inf = Gudhi::multi_filtration::detail::MF_T_inf<Value>;
    dim = bar.dim;
    if constexpr (idx) {
      birth = bar.birth;
      death = -1;
      if (bar.death != nullDeath_) death = bar.death;
    } else {
      birth = slice_[bar.birth];
      death = inf;
      if (bar.death != nullDeath_) death = slice_[bar.death];
      if (!(birth <= death)) {
        birth = inf;
        death = inf;
      }
    }
  }

  template <bool idx, typename Value>
  Barcode<Value> _get_barcode(int maxDim) {
    auto barcodeIndices = persistence_->get_barcode();
    Barcode<Value> out(barcodeIndices.size());
    Index i = 0;
    for (const auto& bar : barcodeIndices) {
      if (bar.dim <= maxDim) {
        _retrieve_interval<idx>(bar, out[i].dim, out[i].birth, out[i].death);
        ++i;
      }
    }
    out.resize(i);
    return out;
  }

  template <bool idx, typename Value>
  Multi_dimensional_barcode<Value> _get_barcode_by_dim(int maxDim) {
    // TODO: This doesn't allow for negative dimensions
    // Hannah: not sure what this comment means ?
    Multi_dimensional_barcode<Value> out(maxDim + 1);
    Value birth, death;
    Dimension dim;
    for (const auto& bar : persistence_->get_barcode()) {
      if (bar.dim <= maxDim) {
        _retrieve_interval<idx>(bar, dim, birth, death);
        out[dim].emplace_back(birth, death, dim);
      }
    }
    return out;
  }

  template <bool idx, typename Value>
  Flat_barcode<Value> _get_flat_barcode(int maxDim) {
    auto barcodeIndices = persistence_->get_barcode();
    Flat_barcode<Value> out(barcodeIndices.size());
    Index i = 0;
    Dimension dim;  // dummy
    for (const auto& bar : barcodeIndices) {
      if (bar.dim <= maxDim) {
        _retrieve_interval<idx>(bar, dim, out[i][0], out[i][1]);
        ++i;
      }
    }
    out.resize(i);
    return out;
  }

  template <bool idx, typename Value>
  Multi_dimensional_flat_barcode<Value> _get_flat_barcode_by_dim(int maxDim) {
    Multi_dimensional_flat_barcode<Value> out(maxDim + 1);
    Value birth, death;
    Dimension dim;
    for (const auto& bar : persistence_->get_barcode()) {
      if (bar.dim <= maxDim) {
        _retrieve_interval<idx>(bar, dim, birth, death);
        out[dim].emplace_back(std::array<Value, 2>{birth, death});
      }
    }
    return out;
  }
};

}  // namespace multi_persistence
}  // namespace Gudhi

#endif  // GUDHI_MP_SLICER_H_INCLUDED