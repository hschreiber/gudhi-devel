/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file complex_helpers.h
 * @author Hannah Schreiber
 */

#ifndef GUDHI_MP_COMPLEX_HELPERS_H_
#define GUDHI_MP_COMPLEX_HELPERS_H_

#include <algorithm>
#include <fstream>
#include <cstddef>
#include <iomanip>
#include <iterator>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gudhi/Debug_utils.h>
#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Bitmap_cubical_complex_base.h>
#include <gudhi/Simplex_tree.h>
#include <gudhi/Multi_persistence/Box.h>

namespace Gudhi {
namespace multi_persistence {

namespace detail {

template <class Index, class Boundaries>
inline void _compute_union(std::size_t i, const Boundaries& boundaries, std::vector<std::vector<Index>>& vertices,
                           std::vector<Index>& tmp) {
  auto& vi = vertices[i];
  const auto& b = boundaries[i];
  vi = vertices[b[0]];
  for (std::size_t k = 1; k < b.size(); ++k) {
    const auto& other = vertices[b[k]];
    tmp.clear();
    std::set_union(vi.begin(), vi.end(), other.begin(), other.end(), std::back_inserter(tmp));
    vi.swap(tmp);
  }
}

}  // namespace detail

template <class Index>
constexpr Index null_vertex() {
  return static_cast<Index>(-1);
}

// boundaries ordered by dimension and empty boundaries are of lowest dimension
template <class Index, class Boundaries, class Dimensions>
inline std::vector<std::vector<Index>> get_vertices_from_ordered_boundaries(const Boundaries& boundaries,
                                                                            const Dimensions& dimensions,
                                                                            int maxDim = -1) {
  GUDHI_CHECK(boundaries.size() == dimensions.size(),
              std::invalid_argument("There should be as many dimensions than boundaries."));

  if (dimensions.size() == 0) return {};

  const std::size_t numberOfCells =
      (dimensions.back() <= maxDim || maxDim < 0)
          ? boundaries.size()
          : static_cast<std::size_t>(
                std::distance(dimensions.begin(), std::upper_bound(dimensions.begin(), dimensions.end(), maxDim)));
  if (numberOfCells == 0) return {};

  GUDHI_CHECK(boundaries[0].empty(), std::invalid_argument("At least one cell with empty boundary is required."));

  std::vector<std::vector<Index>> vertices(numberOfCells);

  // No vertices of dimension 0: every leaf is null, so every cell's set is just {-1}.
  if (dimensions[0] != 0) {
    for (auto& v : vertices) v.assign(1, null_vertex<Index>());
    return vertices;
  }

  std::size_t curr = 0;
  while (curr < numberOfCells && boundaries[curr].empty()) {
    vertices[curr].assign(1, static_cast<Index>(curr));
    ++curr;
  }

  std::vector<Index> tmp;
  GUDHI_CHECK_code(int prevDim = 0;);
  while (curr < numberOfCells) {
    GUDHI_CHECK(dimensions[curr] > prevDim, std::invalid_argument("Boundaries are not ordered by dimension!"));
    GUDHI_CHECK(!boundaries[curr].empty(),
                std::invalid_argument("There should be no empty boundary which is not of dimension 0"));
    // facets have smaller indices
    detail::_compute_union<Index>(curr, boundaries, vertices, tmp);
    ++curr;
    GUDHI_CHECK_code(if (curr < numberOfCells && dimensions[curr] != dimensions[curr - 1]) prevDim =
                         dimensions[curr - 1]);
  }
  return vertices;
}

// general case
template <class Index, class Boundaries, class Dimensions>
inline std::vector<std::vector<Index>> get_vertices_from_boundaries(const Boundaries& boundaries,
                                                                    const Dimensions& dimensions, int maxDim = -1) {
  GUDHI_CHECK(boundaries.size() == dimensions.size(),
              std::invalid_argument("There should be as many dimensions than boundaries."));

  if (dimensions.size() == 0) return {};

  const std::size_t numberOfCells = boundaries.size();
  std::vector<std::vector<Index>> vertices(numberOfCells);

  // initialize leafs/vertices
  Index c = 0;
  GUDHI_CHECK_code(std::size_t leaves = 0;);
  for (std::size_t i = 0; i < boundaries.size(); ++i) {
    if (boundaries[i].empty()) {
      vertices[i].assign(1, dimensions[i] == 0 ? c++ : null_vertex<Index>());
      GUDHI_CHECK_code(++leaves;);
    }
  }
  GUDHI_CHECK(leaves > 0, std::invalid_argument("At least one boundaries has to be empty."));

  // DFS in the tree of face/coface relation
  enum : unsigned char { NEW = 0, IN_PROGRESS = 1, DONE = 2 };
  std::vector<unsigned char> state(numberOfCells);
  for (std::size_t i = 0; i < numberOfCells; ++i)
    state[i] = (boundaries[i].empty() || (maxDim >= 0 && dimensions[i] > maxDim)) ? DONE : NEW;

  // TODO: replace this with the recursive version?
  // non-recursion is to avoid possible stack overflow if boundaries is malformed.
  // but not so sure that should really happen and the recursive version would be much shorter to write
  std::vector<Index> tmp;
  std::vector<std::pair<std::size_t, std::size_t>> stack;  // (cell, next child position)

  for (std::size_t root = 0; root < numberOfCells; ++root) {
    if (state[root] != NEW) continue;
    state[root] = IN_PROGRESS;
    stack.emplace_back(root, 0);

    while (!stack.empty()) {
      auto& [cell, pos] = stack.back();
      const auto& b = boundaries[cell];

      if (pos < b.size()) {
        auto child = static_cast<std::size_t>(b[pos++]);
        // TODO: Put the throw in a GUDHI_CHECK?
        // This will trigger an endless loop, so it is probably better to throw in any compile mode?
        if (state[child] == IN_PROGRESS) throw std::invalid_argument("Cycle in boundaries.");
        if (state[child] == NEW) {
          state[child] = IN_PROGRESS;
          stack.emplace_back(child, 0);
        }
      } else {
        detail::_compute_union<Index>(cell, boundaries, vertices, tmp);
        state[cell] = DONE;
        stack.pop_back();
      }
    }
  }
  return vertices;
}

template <class FilteredComplex, class F>
inline Box<typename FilteredComplex::Filtration_value::value_type> get_bounding_box_of_complex(
    const FilteredComplex& cpx, F&& for_each) {
  using Filtration_value = typename FilteredComplex::Filtration_value;
  using value_type = typename Filtration_value::value_type;

  if (cpx.is_empty()) return {};

  GUDHI_CHECK(cpx.num_parameters() > 0, std::invalid_argument("Number of parameters are either invalid or not set."));

  const auto numParam = static_cast<std::size_t>(cpx.num_parameters());

  std::vector<value_type> lower(numParam, Filtration_value::T_inf);
  std::vector<value_type> upper(numParam, Filtration_value::T_m_inf);

  std::forward<F>(for_each)([&lower, &upper, numParam](const Filtration_value& f) {
    GUDHI_CHECK(f.num_parameters() == numParam, std::runtime_error("Number of parameters are inconsistent."));
    for (std::size_t g = 0; g < f.num_generators(); ++g) {
      for (std::size_t p = 0; p < numParam; ++p) {
        const value_type v = f(g, p);
        if (!Gudhi::multi_filtration::detail::_is_nan(v) && v != Filtration_value::T_inf &&
            v != Filtration_value::T_m_inf) {
          lower[p] = std::min(lower[p], v);
          upper[p] = std::max(upper[p], v);
        }
      }
    }
  });

  return {std::move(lower), std::move(upper)};
}

template <class FilteredComplex, class F, typename U = typename FilteredComplex::Filtration_value::value_type>
inline void normalize_filtration_values_in_complex(FilteredComplex& cpx, F&& for_each, const Box<U>& box = {}) {
  using Filtration_value = typename FilteredComplex::Filtration_value;
  using value_type = typename Filtration_value::value_type;

  static_assert(!Filtration_value::Storage_policy::has_an_implicit_axis,
                "`normalize_filtration_values` not possible for this filtration value class");

  if (cpx.is_empty()) return;

  const auto numParam = cpx.num_parameters();

  Box<value_type> bounds;
  if (box.is_trivial()) {
    bounds = get_bounding_box_of_complex(cpx, for_each);
    auto& lower = bounds.get_lower_corner();
    auto& upper = bounds.get_upper_corner();
    for (std::size_t p = 0; p < bounds.get_number_of_coordinates(); ++p) {
      // lower is inf if and only if upper is -inf
      if (lower[p] == Filtration_value::T_inf) {
        lower[p] = 0;
        upper[p] = 1;
      }
    }
  } else {
    GUDHI_CHECK(box.get_number_of_coordinates() == static_cast<std::size_t>(numParam),
                std::invalid_argument(
                    "Box does not have the same number of coordinates than number of parameters in the Slicer."));
    const auto& lower = box.get_lower_corner();
    const auto& upper = box.get_upper_corner();
    bounds = {lower.begin(), lower.end(), upper.begin(), upper.end()};
  }

  const auto& lower = bounds.get_lower_corner();
  const auto& upper = bounds.get_upper_corner();

  std::forward<F>(for_each)([&lower, &upper, numParam](Filtration_value& f) {
    GUDHI_CHECK(f.num_parameters() == static_cast<std::size_t>(numParam),
                std::runtime_error("Number of parameters are inconsistent."));
    for (std::size_t p = 0; p < f.num_parameters(); ++p) {
      value_type scale = upper[p] > lower[p] ? upper[p] - lower[p] : static_cast<value_type>(1);
      for (std::size_t g = 0; g < f.num_generators(); ++g) {
        value_type& v = f(g, p);
        if (!Gudhi::multi_filtration::detail::_is_nan(v) && v != Filtration_value::T_inf &&
            v != Filtration_value::T_m_inf) {
          v = (v - lower[p]) / scale;
        }
      }
    }
  });
}

/**
 * @ingroup multi_persistence
 *
 * @brief Builds a complex for the scc format file given. Assumes that every index appearing in a boundary in the file
 * corresponds to a real line in the file (for example, the lowest dimension has always empty boundaries).
 *
 * @tparam MultiFiltrationValue Filtration value class respecting the @ref MultiFiltrationValue concept. It will be
 * used as filtration value type of the new complex.
 * @tparam I Index type for the complex. Default value: std::uint32_t.
 * @tparam D Dimension type for the complex. Default value: int.
 * @param inFilePath Path to scc file.
 * @param isRivetCompatible Set to true if the file is written such that Rivet can read it. See TODO ref.
 * Default value: false.
 * @param isReversed Set to true if the cells in the file are written in increasing dimension order instead of
 * the standard decreasing order. Default value: false.
 * @param shiftDimensions Indicates if there is a shift in the dimension written in the file: if the value is 0, it
 * means that the smallest dimension is 0, if the value is positive, the smallest dimension is assumed to be
 * `shiftDimensions` instead of 0, and if the value is negative, the `abs(shiftDimensions)` smallest dimensions in
 * the file are ignored and the smallest remaining dimension is interpreted as 0. Default value: 0.
 */
template <class FilteredComplex>
inline FilteredComplex build_complex_from_scc_file(
    const std::string& inFilePath, bool isRivetCompatible = false, bool isReversed = false, int shiftDimensions = 0) {
  using Fil = typename FilteredComplex::Filtration_value;
  using Index = typename FilteredComplex::Index;

  std::string line;
  std::ifstream file(inFilePath);
  unsigned int numberOfParameters;

  if (!file.is_open()) {
    // TODO: throw instead?
    std::cerr << "Unable to open input file: " << inFilePath << '\n';
    file.setstate(std::ios::failbit);
    return FilteredComplex();
  }

  auto error = [&file](const std::string& msg) {
    file.close();
    throw std::invalid_argument(msg);
  };
  auto is_comment_or_empty_line = [](const std::string& line) -> bool {
    size_t current = line.find_first_not_of(' ', 0);
    if (current == std::string::npos) return true;  // is empty line
    if (line[current] == '#') return true;          // is comment
    return false;
  };

  while (getline(file, line, '\n') && is_comment_or_empty_line(line));
  if (!file) error("Empty file!");

  if (isRivetCompatible && line != "firep") error("Wrong file format. Should start with 'firep'.");
  if (!isRivetCompatible && line != "scc2020") error("Wrong file format. Should start with 'scc2020'.");

  while (getline(file, line, '\n') && is_comment_or_empty_line(line));
  if (!file) error("Premature ending of the file. Stops before numbers of parameters.");

  if (isRivetCompatible) {
    numberOfParameters = 2;
    getline(file, line, '\n');  // second rivet label
  } else {
    std::size_t current = line.find_first_not_of(' ', 0);
    std::size_t next = line.find_first_of(' ', current);
    numberOfParameters = std::stoi(line.substr(current, next - current));
  }

  while (getline(file, line, '\n') && is_comment_or_empty_line(line));
  if (!file) error("Premature ending of the file. Not a single cell was specified.");

  std::vector<unsigned int> counts;
  Index numberOfCells = 0;
  counts.reserve(line.size() + shiftDimensions);
  std::size_t current = line.find_first_not_of(' ', 0);
  if (shiftDimensions != 0 && isReversed && current != std::string::npos) {
    if (shiftDimensions > 0) {
      counts.resize(shiftDimensions, 0);
    } else {
      for (int i = shiftDimensions; i < 0 && current != std::string::npos; ++i) {
        std::size_t next = line.find_first_of(' ', current);
        current = line.find_first_not_of(' ', next);
      }
    }
  }
  while (current != std::string::npos) {
    std::size_t next = line.find_first_of(' ', current);
    counts.push_back(std::stoi(line.substr(current, next - current)));
    numberOfCells += counts.back();
    current = line.find_first_not_of(' ', next);
  }
  if (shiftDimensions != 0 && !isReversed) {
    counts.resize(counts.size() + shiftDimensions, 0);
  }

  std::size_t dimIt = 0;
  while (dimIt < counts.size() && counts[dimIt] == 0) ++dimIt;

  if (dimIt == counts.size()) return FilteredComplex();

  std::size_t shift = isReversed ? 0 : counts[dimIt];
  unsigned int nextShift = isReversed ? 0 : (counts.size() - dimIt) == 1 ? 0 : counts[dimIt + 1];
  unsigned int tmpNextShift = counts[dimIt];

  auto get_boundary = [&isReversed, &numberOfCells](const std::string& line, std::size_t start,
                                                    std::size_t shift) -> std::vector<Index> {
    std::vector<Index> res;
    res.reserve(line.size() - start);
    std::size_t current = line.find_first_not_of(' ', start);
    while (current != std::string::npos) {
      std::size_t next = line.find_first_of(' ', current);
      Index idx = std::stoi(line.substr(current, next - current)) + shift;
      res.push_back(isReversed ? idx : numberOfCells - 1 - idx);
      current = line.find_first_not_of(' ', next);
    }
    std::sort(res.begin(), res.end());
    return res;
  };
  auto get_filtration_value = [numberOfParameters, &error](const std::string& line, std::size_t end) -> Fil {
    std::vector<typename Fil::value_type> res;
    res.reserve(end);
    bool isPlusInf = true;
    bool isMinusInf = true;
    std::size_t current = line.find_first_not_of(' ', 0);
    while (current < end) {
      std::size_t next = line.find_first_of(' ', current);
      res.push_back(std::stod(line.substr(current, next - current)));
      if (isPlusInf && res.back() != Fil::T_inf) isPlusInf = false;
      if (isMinusInf && res.back() != Fil::T_m_inf) isMinusInf = false;
      current = line.find_first_not_of(' ', next);
    }
    if (isPlusInf) return Fil::inf(numberOfParameters);
    if (isMinusInf) return Fil::minus_inf(numberOfParameters);
    if (res.size() % numberOfParameters != 0) error("Wrong format. The number of parameters does not match.");
    return Fil(res.begin(), res.end(), numberOfParameters);
  };

  typename FilteredComplex::Boundary_container boundaries(numberOfCells);
  typename FilteredComplex::Dimension_container dimensions(numberOfCells);
  typename FilteredComplex::Filtration_value_container filtrationValues(numberOfCells);
  std::size_t i = 0;
  // because of possible negative dimension shifts, the document should not always be read to the end
  // therefore `dimIt < counts.size()` is also a stop condition
  while (getline(file, line, '\n') && dimIt < counts.size()) {
    if (!is_comment_or_empty_line(line)) {
      std::size_t sep = line.find_first_of(';', 0);
      filtrationValues[i] = get_filtration_value(line, sep);
      boundaries[i] = get_boundary(line, sep + 1, shift);
      dimensions[i] = isReversed ? dimIt : counts.size() - 1 - dimIt;

      --counts[dimIt];
      while (dimIt < counts.size() && counts[dimIt] == 0) {
        ++dimIt;
        if (dimIt != counts.size()) {
          shift += nextShift;
          nextShift = isReversed ? tmpNextShift : dimIt < counts.size() - 1 ? counts[dimIt + 1] : 0;
          tmpNextShift = counts[dimIt];
        }
      }
      ++i;
    }
  }

  if (!isReversed) {  // to order by dimension
    std::reverse(dimensions.begin(), dimensions.end());
    std::reverse(boundaries.begin(), boundaries.end());
    std::reverse(filtrationValues.begin(), filtrationValues.end());
  }

  file.close();

  return FilteredComplex(std::move(boundaries), std::move(dimensions), std::move(filtrationValues));
}

/**
 * @ingroup multi_persistence
 *
 * @brief Writes the given complex into a file with scc format. Assumes that every index appearing in a boundary of
 * the complex corresponds to an existing index in the complex (for example, the lowest dimension has always empty
 * boundaries).
 *
 * @tparam MultiFiltrationValue Filtration value of the given complex.
 * @tparam I Index type of the complex.
 * @tparam D Dimension type of the complex.
 * @param outFilePath Path with file name into which to write.
 * @param complex Complex to write. Every index appearing in a boundary of the complex has to correspond to an existing
 * index in the complex
 * @param degree TODO Default value: -1.
 * @param rivetCompatible Set to true if the written file has to be Rivet compatible. Note that Rivet only accepts
 * bi-filtrations. Default value: false.
 * @param ignoreLastGenerators Set to true, if the generators with last dimension in the list should be ignored
 * (maximal dimension by default, minimal dimension if `reverse` is true). Default value: false.
 * @param stripComments Set to true, if no comment should be written in the file (comments are lines starting with `#`
 * and which are ignored when read). Default value: false.
 * @param reverse Set to true if the generators should be written in increasing order of dimension instead of
 * decreasing. Default value: false.
 */
template <class FilteredComplex>
inline void write_complex_to_scc_file(const std::string& outFilePath,
                                      const FilteredComplex& complex,
                                      int degree = -1, bool rivetCompatible = false, bool ignoreLastGenerators = false,
                                      bool stripComments = false, bool reverse = false) {
  if (!complex.is_ordered_by_dimension()) {
    // other solution would be to call build_permuted_complex ourself, but this is a good way to make the
    // user aware of it.
    throw std::invalid_argument(
        "The given complex has to be ordered by dimension. If it is not the case, call this method with "
        "`build_permuted_complex(complex).first` or `build_permuted_complex(complex, permutation_by_dim)` instead.");
    return;
  }

  unsigned int numberOfParameters = complex.num_parameters();

  std::ofstream file(outFilePath);

  if (rivetCompatible)
    file << "firep\n";
  else
    file << "scc2020\n";

  // TODO: change line for gudhi
  if (!stripComments && !rivetCompatible)
    file << "# This file was generated by multipers (https://github.com/DavidLapous/multipers).\n";

  if (!stripComments && !rivetCompatible) file << "# Number of parameters\n";

  if (rivetCompatible) {
    GUDHI_CHECK(numberOfParameters == 2, "Rivet only handles bifiltrations.");
    file << "Filtration 1\n";
    file << "Filtration 2\n";
  } else {
    file << std::to_string(numberOfParameters) << "\n";
  }

  if (!stripComments) file << "# Sizes of generating sets\n";

  using Fil = typename FilteredComplex::Filtration_value;

  int maxDim = complex.get_max_dimension();
  int minDim = maxDim;
  const auto& dimensions = complex.get_dimensions();

  std::vector<std::vector<std::size_t>> indicesByDim(maxDim + 1);
  std::vector<std::size_t> shiftedIndices(complex.get_number_of_cycle_generators());
  for (std::size_t i = 0; i < complex.get_number_of_cycle_generators(); ++i) {
    auto dim = dimensions[i];
    minDim = dim < minDim ? dim : minDim;
    auto& atDim = indicesByDim[reverse ? dim : maxDim - dim];
    shiftedIndices[i] = atDim.size();
    atDim.push_back(i);
  }
  if (degree < 0) degree = minDim;
  int minIndex = reverse ? degree - 1 : 0;
  int maxIndex = reverse ? maxDim : maxDim - degree + 1;
  maxIndex = std::max(maxIndex, -1);
  if (ignoreLastGenerators) maxIndex--;
  if (rivetCompatible) minIndex = maxIndex - 2;

#ifdef DEBUG_TRACES
  std::cout << "minDim = " << minDim << " maxDim = " << maxDim << " minIndex = " << minIndex
            << " maxIndex = " << maxIndex << " degree = " << degree << std::endl;
#endif

  auto print_fil_values = [&](const Fil& fil) {
    GUDHI_CHECK(fil.num_parameters() == numberOfParameters, "Filtration value has wrong number of parameters.");
    for (unsigned int g = 0; g < fil.num_generators(); ++g) {
      for (unsigned int p = 0; p < fil.num_parameters(); ++p) {
        file << fil(g, p) << " ";
      }
    }
  };

  for (int i = std::min(0, minIndex); i < std::max(0, minIndex); ++i) file << 0 << " ";
  for (int i = std::max(minIndex, 0); i <= std::min(maxDim, maxIndex); ++i) {
    file << indicesByDim[i].size() << " ";
  }
  if (!rivetCompatible)
    for (int i = maxIndex + 1; i <= maxDim; ++i) file << 0 << " ";
  if (maxIndex > maxDim) file << 0;
  file << "\n";

  // Only 0s where written on the line before
  if (maxIndex < 0) return;

  file << std::setprecision(std::numeric_limits<typename Fil::value_type>::digits);

  std::size_t startIndex = reverse ? minIndex + 1 : minIndex;
  std::size_t endIndex = reverse ? maxIndex + 1 : maxIndex;
  const auto& filtValues = complex.get_filtration_values();
  const auto& boundaries = complex.get_boundaries();
  int currDim;
  if (reverse)
    currDim = minIndex == -1 ? 0 : minIndex;
  else
    currDim = maxIndex == maxDim + 1 ? maxDim + 1 : maxDim;

  if (reverse) {
    if (!stripComments) file << "# Block of dimension " << currDim++ << "\n";
    if (minIndex >= 0) {
      for (auto index : indicesByDim[minIndex]) {
        print_fil_values(filtValues[index]);
        file << ";\n";
      }
    }
  }
  for (std::size_t i = startIndex; i < endIndex; ++i) {
    if (!stripComments) {
      file << "# Block of dimension " << currDim << "\n";
      if (reverse)
        ++currDim;
      else
        --currDim;
    }
    for (auto index : indicesByDim[i]) {
      print_fil_values(filtValues[index]);
      file << "; ";
      for (auto b : boundaries[index]) file << shiftedIndices[b] << " ";
      file << "\n";
    }
  }
  if (!reverse) {
    if (!stripComments) file << "# Block of dimension " << currDim << "\n";
    if (maxIndex <= maxDim) {
      for (auto index : indicesByDim[maxIndex]) {
        print_fil_values(filtValues[index]);
        file << ";\n";
      }
    }
  }
}

/**
 * @ingroup multi_persistence
 *
 * @brief Builds a complex from the given bitmap. The bitmap here is a grid where each node contains a 1-critical
 * filtration value, which will be interpreted as a vertex in a cubical complex. The filtration values of the higher
 * dimensional cells are deduced by taking at each parameter the maximal value of its facets at this parameter.
 *
 * Note that for the bitmap to represent a valid multi-parameter filtration, all filtration values have to have the
 * same number of parameters. The behaviour is undefined otherwise.
 *
 * @tparam OneCriticalMultiFiltrationValue Filtration value class respecting the @ref MultiFiltrationValue concept.
 * It will be used as filtration value type of the new complex.
 * @tparam I Index type for the complex. Default value: std::uint32_t.
 * @tparam D Dimension type for the complex. Default value: int.
 * @param vertexValues Bitmap with 1-critical filtration values. Represented as a single vector, the next input
 * parameter @p shape indicates the shape of the real bitmap.
 * @param shape Shape of the bitmap. E.g., if @p shape is \f$ {3, 4} \f$, then the bitmap is a \f$ (4 x 3) \f$ grid
 * with four lines and three columns. The vector @p vertexValues should then contain 12 elements: the three first
 * elements will be read as the first line, the three next elements as the second line etc. until having 4 lines.
 */
template <class FilteredComplex>
inline FilteredComplex build_complex_from_bitmap(
    const std::vector<typename FilteredComplex::Filtration_value>& vertexValues, const std::vector<unsigned int>& shape) {
  using Fil = typename FilteredComplex::Filtration_value;
  using Index = typename FilteredComplex::Index;
  using Bitmap_cubical_complex_base = Gudhi::cubical_complex::Bitmap_cubical_complex_base<char>;
  using Bitmap_cubical_complex = Gudhi::cubical_complex::Bitmap_cubical_complex<Bitmap_cubical_complex_base>;

  if (shape.empty() || vertexValues.empty()) return FilteredComplex();

  unsigned int numberOfParameters = vertexValues[0].num_parameters();

  Bitmap_cubical_complex cub(shape, std::vector<char>(vertexValues.size()), false);

  const unsigned int numberOfSimplices = cub.num_simplices();

  typename FilteredComplex::Dimension_container dimensions(numberOfSimplices);
  typename FilteredComplex::Boundary_container boundaries(numberOfSimplices);
  unsigned int i = 0;
  for (unsigned int d = 0; d < shape.size() + 1; ++d) {
    for (auto sh : cub.skeleton_simplex_range(d)) {
      cub.assign_key(sh, i);
      dimensions[i] = d;
      auto& col = boundaries[i];
      for (auto b : cub.boundary_simplex_range(sh)) col.push_back(cub.key(b));
      std::sort(col.begin(), col.end());
      ++i;
    }
  }

  std::vector<std::vector<Index>> vertices = get_vertices_from_ordered_boundaries<Index>(boundaries, dimensions);
  typename FilteredComplex::Filtration_value_container filtrationValues(numberOfSimplices, Fil(numberOfParameters));
  for (Index g = 0; g < numberOfSimplices; ++g) {
    for (auto v : vertices[g]) {
      for (Index p = 0; p < numberOfParameters; ++p) {
        // 1-critical
        filtrationValues[g](0, p) = std::max(filtrationValues[g](0, p), vertexValues[v](0, p));
      }
    }
  }

  return FilteredComplex(std::move(boundaries), std::move(dimensions), std::move(filtrationValues));
}

/**
 * @ingroup multi_persistence
 *
 * @brief Builds a complex from the given simplex tree. The complex will be ordered by dimension.
 *
 * @note The key values in the simplex tree nodes will be overwritten.
 *
 * @tparam MultiFiltrationValue Class following the @ref MultiFiltrationValue concept.
 * @tparam SimplexTreeOptions Class following the @ref SimplexTreeOptions concept. Additionally, if
 * `SimplexTreeOptions::Filtration_value` and `MultiFiltrationValue` are not the same type, the `as_type` method of
 * `SimplexTreeOptions::Filtration_value` has to be able to copy the value as an `MultiFiltrationValue` type.
 * @tparam I Index type for the complex. Default value: std::uint32_t.
 * @tparam D Dimension type for the complex. Default value: int.
 * @param simplexTree Simplex tree to convert. The key values of the simplex tree will be overwritten.
 */
template <class FilteredComplex, class SimplexTreeOptions>
inline FilteredComplex build_complex_from_simplex_tree(
    Simplex_tree<SimplexTreeOptions>& simplexTree) {
      using MultiFiltrationValue = typename FilteredComplex::Filtration_value;

  // TODO: is_multi_filtration will discriminate all pre-made multi filtration classes, but not any user made
  // class following the MultiFiltrationValue concept (as it was more thought for inner use). The tests should be
  // re-thought or this one just removed.
  static_assert(multi_filtration::detail::RangeTraits<MultiFiltrationValue>::is_multi_filtration,
                "Target filtration value type has to correspond to the MultiFiltrationValue concept.");

  const unsigned int numberOfSimplices = simplexTree.num_simplices();

  if (numberOfSimplices == 0) return FilteredComplex();

  typename FilteredComplex::Dimension_container dimensions(numberOfSimplices);
  typename FilteredComplex::Boundary_container boundaries(numberOfSimplices);
  typename FilteredComplex::Filtration_value_container filtrationValues(numberOfSimplices);

  unsigned int i = 0;
  // keys for boundaries have to be assigned first as we cannot use filtration_simplex_range to ensure that a face
  // appears before its cofaces.
  for (auto sh : simplexTree.complex_simplex_range()) {
    simplexTree.assign_key(sh, i);
    dimensions[i] = simplexTree.dimension(sh);
    ++i;
  }

  // Order simplices by dimension as an ordered Complex is more performant
  std::vector<unsigned int> newToOldIndex(numberOfSimplices);
  std::vector<unsigned int> oldToNewIndex(numberOfSimplices);
  std::iota(newToOldIndex.begin(), newToOldIndex.end(), 0);
  // stable sort to make the new complex more predicable and closer to a lexicographical sort in addition to dimension
  std::stable_sort(newToOldIndex.begin(), newToOldIndex.end(),
                   [&dimensions](unsigned int i, unsigned int j) { return dimensions[i] < dimensions[j]; });
  // Is there a way to directly get oldToNewIndex without constructing newToOldIndex?
  for (unsigned int k = 0; k < numberOfSimplices; ++k) {
    oldToNewIndex[newToOldIndex[k]] = k;
  }

  for (auto sh : simplexTree.complex_simplex_range()) {
    auto index = oldToNewIndex[simplexTree.key(sh)];
    dimensions[index] = simplexTree.dimension(sh);
    if constexpr (std::is_same_v<MultiFiltrationValue, typename SimplexTreeOptions::Filtration_value>) {
      filtrationValues[index] = simplexTree.filtration(sh);
    } else {
      filtrationValues[index] = simplexTree.filtration(sh).template as_type<MultiFiltrationValue>();
    }
    typename FilteredComplex::Boundary boundary(dimensions[index] == 0 ? 0 : dimensions[index] + 1);
    unsigned int j = 0;
    for (auto b : simplexTree.boundary_simplex_range(sh)) {
      boundary[j] = oldToNewIndex[simplexTree.key(b)];
      ++j;
    }
    std::sort(boundary.begin(), boundary.end());
    boundaries[index] = std::move(boundary);
  }

  return FilteredComplex(std::move(boundaries), std::move(dimensions), std::move(filtrationValues));
}

}  // namespace multi_persistence
}  // namespace Gudhi

#endif  // GUDHI_MP_COMPLEX_HELPERS_H_