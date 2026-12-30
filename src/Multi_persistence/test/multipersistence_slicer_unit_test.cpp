/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2025 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <memory>
#include <stdexcept>
#include <sstream>
#include <type_traits>
#include <utility>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "multi_persistence"
#include <boost/test/unit_test.hpp>
#include <boost/mpl/list.hpp>

#ifdef GUDHI_USE_TBB
#include <oneapi/tbb/parallel_for.h>
#endif

#include <gudhi/Multi_parameter_filtered_complex.h>
#include <gudhi/Slicer.h>
#include <gudhi/Multi_filtration/Flat_array_filtration.h>
#include <gudhi/Multi_filtration/Nested_array_filtration.h>
#include <gudhi/Multi_parameter_filtration_value.h>
#include <gudhi/Multi_persistence/Persistence_interface_homology.h>
#include <gudhi/Multi_persistence/Persistence_interface_cohomology.h>
#include <gudhi/Multi_persistence/Persistence_interface_vineyard.h>
#include <gudhi/Multi_persistence/Line.h>

using Gudhi::multi_filtration::Flat_array_filtration;
using Gudhi::multi_filtration::Multi_parameter_filtration_value;
using Gudhi::multi_filtration::Nested_array_filtration;
using Gudhi::multi_persistence::Line;
using Gudhi::multi_persistence::Multi_parameter_filtered_complex;
using Gudhi::multi_persistence::Persistence_interface_cohomology;
using Gudhi::multi_persistence::Persistence_interface_homology;
using Gudhi::multi_persistence::Persistence_interface_vineyard;
using Gudhi::multi_persistence::Slicer;
using Gudhi::multi_persistence::Slicer_complex_backend;
using Gudhi::multi_persistence::Slicer_complex_topology;
using Gudhi::multi_persistence::Slicer_persistence_backend;

using I = std::uint32_t;
using D = int;
using T = double;
using Bar = Gudhi::persistence_matrix::Persistence_interval<int, T>;
using Barcode = std::vector<Bar>;
using Flat_barcode = std::vector<std::array<T, 2>>;
using Multi_dimensional_barcode = std::vector<Barcode>;
using Multi_dimensional_flat_barcode = std::vector<Flat_barcode>;
using Test_barcode = std::vector<std::pair<T, T>>;
using Test_multi_dimensional_barcode = std::vector<Test_barcode>;

struct Multi_persistence_r_options
    : Gudhi::persistence_matrix::Default_options<Gudhi::persistence_matrix::Column_types::INTRUSIVE_SET, true> {
  using Index = I;
  using Dimension = D;
  static const bool has_column_pairings = true;
};

struct Multi_persistence_ru_options : Multi_persistence_r_options {
  static const bool can_retrieve_representative_cycles = true;
};

struct Multi_persistence_chain_options : Multi_persistence_ru_options {
  static const bool is_of_boundary_type = false;
  static const Gudhi::persistence_matrix::Column_indexation_types column_indexation_type =
      Gudhi::persistence_matrix::Column_indexation_types::POSITION;
};

struct Multi_persistence_vineyard_ru_options : Gudhi::vineyard::Default_vineyard_options {
  static constexpr bool is_RU = true;
};

struct Multi_persistence_vineyard_chain_options : Gudhi::vineyard::Default_vineyard_options {
  static constexpr bool is_RU = false;
};

using Flat_MFV = Multi_parameter_filtration_value<Flat_array_filtration<T>>;
using Nested_MFV = Multi_parameter_filtration_value<Nested_array_filtration<T>>;
using Flat_complex = Multi_parameter_filtered_complex<Flat_MFV, I, D>;
using Nested_complex = Multi_parameter_filtered_complex<Nested_MFV, I, D>;

// A slicer is built from a complex and a persistence backend
template <class Cpx, class Pers>
struct Variant {
  using Complex = Cpx;
  using Persistence = Pers;
};

using list_of_tested_variants = boost::mpl::list<
    Variant<Flat_complex, Persistence_interface_homology<Multi_persistence_r_options, Flat_MFV>>,
    Variant<Flat_complex, Persistence_interface_homology<Multi_persistence_ru_options, Flat_MFV>>,
    Variant<Flat_complex, Persistence_interface_homology<Multi_persistence_chain_options, Flat_MFV>>,
    Variant<Flat_complex, Persistence_interface_cohomology<Flat_MFV>>,
    Variant<Flat_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_ru_options, T>>,
    Variant<Flat_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_chain_options, T>>,
    Variant<Nested_complex, Persistence_interface_homology<Multi_persistence_r_options, Nested_MFV>>,
    Variant<Nested_complex, Persistence_interface_homology<Multi_persistence_ru_options, Nested_MFV>>,
    Variant<Nested_complex, Persistence_interface_homology<Multi_persistence_chain_options, Nested_MFV>>,
    Variant<Nested_complex, Persistence_interface_cohomology<Nested_MFV>>,
    Variant<Nested_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_ru_options, T>>,
    Variant<Nested_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_chain_options, T>>>;
// backends supporting representative cycles
using list_of_tested_variants2 = boost::mpl::list<
    Variant<Flat_complex, Persistence_interface_homology<Multi_persistence_ru_options, Flat_MFV>>,
    Variant<Flat_complex, Persistence_interface_homology<Multi_persistence_chain_options, Flat_MFV>>,
    Variant<Flat_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_ru_options, T>>,
    Variant<Flat_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_chain_options, T>>,
    Variant<Nested_complex, Persistence_interface_homology<Multi_persistence_ru_options, Nested_MFV>>,
    Variant<Nested_complex, Persistence_interface_homology<Multi_persistence_chain_options, Nested_MFV>>,
    Variant<Nested_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_ru_options, T>>,
    Variant<Nested_complex, Persistence_interface_vineyard<Multi_persistence_vineyard_chain_options, T>>>;

template <class Fil>
Multi_parameter_filtered_complex<Fil, I, D> build_rep_cycle_input_complex() {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<T>;

  BC bc = {{}, {}, {}, {}, {}, {0, 4}, {1, 4}, {0, 1}, {2, 4}, {3, 4}, {2, 3}, {1, 3}, {5, 6, 7}, {8, 9, 10}};

  DC dc = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2};

  FC fc = {ini{0, 0},
           ini{1, 1},
           ini{2, 2},
           ini{3, 3},
           ini{4, 4},
           ini{5, 5},
           ini{6, 6},
           ini{7, 7},
           ini{8, 8},
           ini{9, 9},
           ini{10, 10},
           ini{11, 11},
           ini{12, 12},
           ini{13, 13}};

  return Complex(bc, dc, fc);
}

template <class Fil>
Multi_parameter_filtered_complex<Fil, I, D> build_rep_cycle_input_complex2() {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<T>;

  BC bc = {{},     {},     {},     {},     {},        {0, 4},     {1, 4},    {0, 1},
           {2, 4}, {3, 4}, {2, 3}, {1, 3}, {5, 6, 7}, {6, 9, 11}, {8, 9, 10}};

  DC dc = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2};

  FC fc = {ini{0, 0},
           ini{1, 1},
           ini{2, 2},
           ini{3, 3},
           ini{4, 4},
           ini{5, 5},
           ini{6, 6},
           ini{7, 7},
           ini{8, 8},
           ini{9, 9},
           ini{10, 10},
           ini{11, 11},
           ini{12, 12},
           ini{13, 13},
           ini{14, 14}};

  return Complex(bc, dc, fc);
}

template <class Fil>
Multi_parameter_filtered_complex<Fil, I, D> build_simple_input_complex() {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<T>;

  BC bc = {{}, {}, {}, {0, 1}, {1, 2}, {0, 2}, {3, 4, 5}, {}, {1, 7}};
  DC dc = {0, 0, 0, 1, 1, 1, 2, 0, 1};
  FC fc = {ini{0, 2, 2},
           ini{0, 2, 1},
           ini{0, 1, 3},
           ini{3, 2, 3},
           ini{3, 4, 5},
           ini{6, 3, 5},
           ini{6, 5, 6},
           ini{5, 6, 8},
           ini{5, 7, 8}};

  return Complex(bc, dc, fc);
}

// Fixture for one variant: the complex and the backend have to outlive the slicers
template <class V>
struct Input {
  using Complex = typename V::Complex;
  using Fil = typename Complex::Filtration_value;
  using Persistence = typename V::Persistence;

  Complex cpx = build_simple_input_complex<Fil>();
  Persistence pers;
};

BOOST_AUTO_TEST_CASE(slicer_usage) {
  Persistence_interface_cohomology<Flat_MFV> pers;
  Flat_complex cpx = build_simple_input_complex<Flat_MFV>();
  Slicer slicer(&cpx, &pers);
  static_assert(std::is_same_v<decltype(slicer), Slicer<Flat_MFV>>);

  slicer.push_to({0, 1, 1});
  slicer.initialize_persistence_computation();
  BOOST_CHECK_EQUAL(slicer.get_barcode().size(), 3);
  BOOST_CHECK(pers.is_initialized());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_owns_nothing_but_the_slice, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  using Complex = typename V::Complex;
  using Persistence = typename V::Persistence;

  using Fil = typename Complex::Filtration_value;
  static_assert(std::is_base_of_v<Slicer_complex_backend<Fil>, Complex>);
  static_assert(std::is_base_of_v<Slicer_complex_topology<>, Slicer_complex_backend<Fil>>);
  static_assert(std::is_base_of_v<Slicer_persistence_backend<T>, Persistence>);
  static_assert(std::is_constructible_v<Slicer_t, const Complex*, Persistence*>);
  static_assert(!std::is_constructible_v<Slicer_t, const Complex&, Persistence&>);
  static_assert(!std::is_constructible_v<Slicer_t, Complex&&, Persistence&&>);

  Input<V> in;
  const Complex reference(in.cpx);

  {
    Slicer_t s(&in.cpx, &in.pers);
    s.push_to({0, 1, 1});
    s.initialize_persistence_computation(false);
    BOOST_CHECK(s.get_filtered_complex() == &in.cpx);
    BOOST_CHECK(s.get_persistence_algorithm() == &in.pers);
  }

  // destroying or using the slicer does not destroy them
  BOOST_CHECK(in.cpx == reference);
  BOOST_CHECK(in.pers.is_initialized());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_constructors, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Slicer_t empty;
  BOOST_CHECK(empty.get_filtered_complex() == nullptr);
  BOOST_CHECK(empty.get_persistence_algorithm() == nullptr);
  BOOST_CHECK(empty.get_slice().empty());
  BOOST_CHECK(empty.get_current_order().empty());
  BOOST_CHECK(!empty.persistence_computation_is_initialized());

  Input<V> in;
  const std::vector<T> slice = {1, 2, 1, 6, 4, 3, 7, 8, 9};

  auto check = [&](const Slicer_t& s) {
    BOOST_CHECK(s.get_filtered_complex() == &in.cpx);
    BOOST_CHECK(s.get_persistence_algorithm() == &in.pers);
    BOOST_CHECK(s.get_slice() == slice);
    BOOST_CHECK_EQUAL(s.get_number_of_cycle_generators(), 9);
    BOOST_CHECK_EQUAL(s.get_number_of_parameters(), 3);
  };

  Slicer_t s(&in.cpx, &in.pers);
  BOOST_CHECK(s.get_slice() == std::vector<T>(9, 0));
  BOOST_CHECK(!s.persistence_computation_is_initialized());
  s.set_slice(slice);
  check(s);

  Slicer_t copy(s);
  check(copy);
  Slicer_t assigned;
  assigned = s;
  check(assigned);
  Slicer_t moved(std::move(copy));
  check(moved);
  Slicer_t moveAssigned;
  moveAssigned = std::move(assigned);
  check(moveAssigned);

  const auto other = build_rep_cycle_input_complex<typename V::Complex::Filtration_value>();
  typename V::Persistence otherPers;
  moveAssigned = Slicer_t(&other, &otherPers);
  BOOST_CHECK(moveAssigned.get_filtered_complex() == &other);
  BOOST_CHECK(moveAssigned.get_persistence_algorithm() == &otherPers);
  BOOST_CHECK_EQUAL(moveAssigned.get_slice().size(), 14);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_equality, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  using Fil = typename V::Complex::Filtration_value;

  Input<V> in;
  const auto sameContent = in.cpx;
  const auto other = build_rep_cycle_input_complex<Fil>();

  const Slicer_t s(&in.cpx, &in.pers);
  BOOST_CHECK(s == Slicer_t(&in.cpx, &in.pers));
  BOOST_CHECK(s == Slicer_t(&sameContent, &in.pers));
  BOOST_CHECK(!(s == Slicer_t(&other, &in.pers)));
  BOOST_CHECK(Slicer_t() == Slicer_t());
  BOOST_CHECK(!(s == Slicer_t()));
  BOOST_CHECK(!(Slicer_t() == s));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_stream, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;
  Slicer_t s(&in.cpx, &in.pers);
  s.push_to({0, 1, 1});
  s.initialize_persistence_computation(false);

  std::stringstream slicerStream, complexStream;
  slicerStream << s;
  complexStream << in.cpx;
  BOOST_CHECK(slicerStream.str().find(complexStream.str()) != std::string::npos);
}

template <class Slicer_t>
void test_slicer_slice_modifiers(Slicer_t& s) {
  BOOST_CHECK_EQUAL(s.get_slice().size(), 9);
  s.set_slice({0, 0, 0, 2, 3, 3, 5, 5, 5});
  BOOST_CHECK(s.get_slice() == (std::vector<T>{0, 0, 0, 2, 3, 3, 5, 5, 5}));
  s.push_to(Line<T>({0, 1, 1}));
  BOOST_CHECK(s.get_slice() == (std::vector<T>{1, 1, 2, 3, 4, 6, 6, 7, 7}));
  s.set_slice(std::vector<T>(9, 0));
  // a line of another value type
  s.push_to(Line<int>(std::vector<int>{0, 1, 1}));
  BOOST_CHECK(s.get_slice() == (std::vector<T>{1, 1, 2, 3, 4, 6, 6, 7, 7}));
  s.get_slice()[0] = 10;
  BOOST_CHECK_EQUAL(s.get_slice()[0], 10);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_modifiers, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;

  Slicer_t s(&in.cpx, &in.pers);
  test_slicer_slice_modifiers(s);
  Slicer_t copy(s);
  test_slicer_slice_modifiers(copy);

  // slices are not shared between copies
  s.set_slice(std::vector<T>(9, 1));
  copy.set_slice(std::vector<T>(9, 2));
  BOOST_CHECK(s.get_slice() == std::vector<T>(9, 1));
  BOOST_CHECK(copy.get_slice() == std::vector<T>(9, 2));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_sees_complex_modifications, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;
  Slicer_t s(&in.cpx, &in.pers);

  std::vector<std::vector<T>> grid = {{0, 2, 4, 8}, {0, 3, 6, 9}, {0, 4, 8, 16}};
  in.cpx.coarsen_on_grid(grid, false);

  s.push_to({0, 1, 1});
  BOOST_CHECK(s.get_slice() == (std::vector<T>{3, 2, 3, 4, 4, 8, 8, 7, 7}));

  in.cpx.prune_above_dimension(0);
  Slicer_t s2(&in.cpx, &in.pers);
  BOOST_CHECK_EQUAL(s2.get_number_of_cycle_generators(), 4);
  BOOST_CHECK_EQUAL(s2.get_slice().size(), 4);
}

Test_multi_dimensional_barcode get_barcode(const Barcode& barcode) {
  Test_multi_dimensional_barcode out(3);  // depends on build_simple_input_complex()...
  for (const auto& bar : barcode) {
    out[bar.dim].emplace_back(bar.birth, bar.death);
  }
  for (auto& dgm : out) std::sort(dgm.begin(), dgm.end());
  return out;
}

Test_multi_dimensional_barcode get_barcode(const Multi_dimensional_barcode& barcode) {
  Test_multi_dimensional_barcode out(barcode.size());
  for (unsigned int i = 0; i < barcode.size(); ++i) {
    out[i].resize(barcode[i].size());
    for (unsigned int j = 0; j < barcode[i].size(); ++j) {
      out[i][j].first = barcode[i][j].birth;
      out[i][j].second = barcode[i][j].death;
      BOOST_CHECK_EQUAL(i, barcode[i][j].dim);
    }
  }
  for (auto& dgm : out) std::sort(dgm.begin(), dgm.end());
  return out;
}

Test_multi_dimensional_barcode get_barcode(const Multi_dimensional_flat_barcode& barcode) {
  Test_multi_dimensional_barcode out(barcode.size());
  for (unsigned int i = 0; i < barcode.size(); ++i) {
    out[i].resize(barcode[i].size());
    for (unsigned int j = 0; j < out[i].size(); ++j) {
      out[i][j].first = barcode[i][j][0];
      out[i][j].second = barcode[i][j][1];
    }
  }
  for (auto& dgm : out) std::sort(dgm.begin(), dgm.end());
  return out;
}

Test_barcode get_barcode(const Flat_barcode& barcode) {
  Test_barcode out(barcode.size());
  for (unsigned int i = 0; i < out.size(); ++i) {
    out[i].first = barcode[i][0];
    out[i].second = barcode[i][1];
  }
  std::sort(out.begin(), out.end());
  return out;
}

template <class Barcode>
void test_barcode(const Barcode& barcode) {
  auto inf = std::numeric_limits<T>::infinity();
  Test_multi_dimensional_barcode bc = get_barcode(barcode);
  BOOST_CHECK_EQUAL(bc.size(), 3);
  BOOST_CHECK_EQUAL(bc[0].size(), 4);
  BOOST_CHECK(bc[0][0] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[0][1] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[0][2] == (std::pair<T, T>(2, 4)));
  BOOST_CHECK(bc[0][3] == (std::pair<T, T>(inf, inf)));
  BOOST_CHECK_EQUAL(bc[1].size(), 1);
  BOOST_CHECK(bc[1][0] == (std::pair<T, T>(6, inf)));
  BOOST_CHECK_EQUAL(bc[2].size(), 0);
}

template <>
void test_barcode(const Flat_barcode& barcode) {
  auto inf = std::numeric_limits<T>::infinity();
  Test_barcode bc = get_barcode(barcode);
  BOOST_CHECK_EQUAL(bc.size(), 5);
  BOOST_CHECK(bc[0] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[1] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[2] == (std::pair<T, T>(2, 4)));
  BOOST_CHECK(bc[3] == (std::pair<T, T>(6, inf)));
  BOOST_CHECK(bc[4] == (std::pair<T, T>(inf, inf)));
}

template <class Barcode>
void test_barcode_ignore_inf(const Barcode& barcode) {
  auto inf = std::numeric_limits<T>::infinity();
  Test_multi_dimensional_barcode bc = get_barcode(barcode);
  BOOST_CHECK_EQUAL(bc.size(), 3);
  BOOST_CHECK_EQUAL(bc[0].size(), 3);
  BOOST_CHECK(bc[0][0] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[0][1] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[0][2] == (std::pair<T, T>(2, 4)));
  BOOST_CHECK_EQUAL(bc[1].size(), 1);
  BOOST_CHECK(bc[1][0] == (std::pair<T, T>(6, inf)));
  BOOST_CHECK_EQUAL(bc[2].size(), 0);
}

template <>
void test_barcode_ignore_inf(const Flat_barcode& barcode) {
  auto inf = std::numeric_limits<T>::infinity();
  Test_barcode bc = get_barcode(barcode);
  BOOST_CHECK_EQUAL(bc.size(), 4);
  BOOST_CHECK(bc[0] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[1] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[2] == (std::pair<T, T>(2, 4)));
  BOOST_CHECK(bc[3] == (std::pair<T, T>(6, inf)));
}

template <class Slicer_t>
void test_slicer_persistence(Slicer_t& s) {
  using Index = typename Slicer_t::Index;
  T inf = std::numeric_limits<T>::infinity();

  s.set_slice({1, 2, 1, 6, 4, 3, inf, inf, inf});
  s.initialize_persistence_computation(false);

  BOOST_CHECK(s.persistence_computation_is_initialized());
  BOOST_CHECK(s.get_current_order() == (std::vector<Index>{0, 2, 1, 7, 5, 4, 3, 8, 6}));

  test_barcode(s.template get_barcode<true>());
  test_barcode(s.template get_barcode<false>());
  test_barcode(s.template get_flat_barcode<true>());
  test_barcode(s.template get_flat_barcode<false>());

  if (!s.get_persistence_algorithm()->is_vineyard()) {
    s.initialize_persistence_computation(true);

    BOOST_CHECK(s.persistence_computation_is_initialized());
    BOOST_CHECK(s.get_current_order() == (std::vector<Index>{0, 2, 1, 5, 4, 3}));

    test_barcode_ignore_inf(s.template get_barcode<true>());
    test_barcode_ignore_inf(s.template get_barcode<false>());
    test_barcode_ignore_inf(s.template get_flat_barcode<true>());
    test_barcode_ignore_inf(s.template get_flat_barcode<false>());
  }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_persistence, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;

  Slicer_t s(&in.cpx, &in.pers);
  test_slicer_persistence(s);
  Slicer_t copy(s);
  test_slicer_persistence(copy);
  auto independentBackend = s.get_persistence_algorithm()->clone();
  Slicer independent(s);
  independent.set_persistence_algorithm(independentBackend.get());
  test_slicer_persistence(independent);
}

template <class Slicer_t>
Test_multi_dimensional_barcode barcode_on_line(Slicer_t& slicer, int i) {
  slicer.push_to(Line<T>(std::vector<T>{static_cast<T>(i % 5), static_cast<T>(i % 3), static_cast<T>(i % 7)}));
  slicer.initialize_persistence_computation(false);
  return get_barcode(slicer.template get_flat_barcode<true>());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_copies_share_the_computation, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;
  Slicer_t s(&in.cpx, &in.pers);
  Slicer_t copy(s);

  barcode_on_line(s, 1);
  BOOST_CHECK(copy.persistence_computation_is_initialized());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(cloned_backend, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;
  Slicer_t s(&in.cpx, &in.pers);
  const auto barcode = barcode_on_line(s, 1);

  auto backend = s.get_persistence_algorithm()->clone();
  Slicer_t copy(s);
  copy.set_persistence_algorithm(backend.get());

  // the current computation is cloned
  BOOST_CHECK(copy.persistence_computation_is_initialized());
  BOOST_CHECK(get_barcode(copy.template get_flat_barcode<true>()) == barcode);

  // and independent from the original one
  barcode_on_line(copy, 4);
  BOOST_CHECK(get_barcode(s.template get_flat_barcode<true>()) == barcode);
}

// A backend can be given to a new slicer, but its previous computation is not the one of the new complex.
BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_reused_backend, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  using Fil = typename V::Complex::Filtration_value;

  Input<V> in;
  Slicer_t s(&in.cpx, &in.pers);
  barcode_on_line(s, 1);

  const auto other = build_rep_cycle_input_complex<Fil>();
  Slicer_t s2(&other, &in.pers);
  BOOST_CHECK(!s2.persistence_computation_is_initialized());

  s2.push_to({0, 1});
  s2.initialize_persistence_computation(false);
  BOOST_CHECK(s2.persistence_computation_is_initialized());
  BOOST_CHECK(!s.persistence_computation_is_initialized());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_parallel, V, list_of_tested_variants) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;
  const auto reference = in.cpx;

  constexpr int numberOfLines = 64;
  std::vector<Test_multi_dimensional_barcode> expected(numberOfLines);
  for (int i = 0; i < numberOfLines; ++i) {
    typename V::Persistence pers;
    Slicer_t fresh(&in.cpx, &pers);
    expected[i] = barcode_on_line(fresh, i);
  }

  Slicer_t model(&in.cpx, &in.pers);
  std::vector<Test_multi_dimensional_barcode> results(numberOfLines);
  auto compute = [&](int i) {
    auto localBackend = model.get_persistence_algorithm()->clone();
    Slicer local(model);
    local.set_persistence_algorithm(localBackend.get());
    results[i] = barcode_on_line(local, i);
  };
#ifdef GUDHI_USE_TBB
  tbb::parallel_for(0, numberOfLines, compute);
#else
  for (int i = 0; i < numberOfLines; ++i) compute(i);
#endif

  for (int i = 0; i < numberOfLines; ++i) BOOST_CHECK(results[i] == expected[i]);
  BOOST_CHECK(!in.pers.is_initialized());
  BOOST_CHECK(in.cpx == reference);
}

template <class Slicer_t>
void test_slicer_vineyard(Slicer_t& s) {
  auto inf = std::numeric_limits<T>::infinity();

  s.set_slice({1, 2, 1, 6, 4, 3, inf, inf, inf});
  s.initialize_persistence_computation(false);

  Test_multi_dimensional_barcode bc = get_barcode(s.get_barcode());
  BOOST_CHECK_EQUAL(bc.size(), 3);
  BOOST_CHECK_EQUAL(bc[0].size(), 4);
  BOOST_CHECK(bc[0][0] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[0][1] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[0][2] == (std::pair<T, T>(2, 4)));
  BOOST_CHECK(bc[0][3] == (std::pair<T, T>(inf, inf)));
  BOOST_CHECK_EQUAL(bc[1].size(), 1);
  BOOST_CHECK(bc[1][0] == (std::pair<T, T>(6, inf)));
  BOOST_CHECK_EQUAL(bc[2].size(), 0);

  s.push_to(Line<T>({0, 1, 1}));
  s.update_persistence_computation();

  bc = get_barcode(s.get_barcode());
  BOOST_CHECK_EQUAL(bc.size(), 3);
  BOOST_CHECK_EQUAL(bc[0].size(), 4);
  BOOST_CHECK(bc[0][0] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[0][1] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[0][2] == (std::pair<T, T>(2, 4)));
  BOOST_CHECK(bc[0][3] == (std::pair<T, T>(7, 7)));
  BOOST_CHECK_EQUAL(bc[1].size(), 1);
  BOOST_CHECK(bc[1][0] == (std::pair<T, T>(6, 6)));
  BOOST_CHECK_EQUAL(bc[2].size(), 0);

  s.push_to(Line<T>({2, 4, 2}));
  s.update_persistence_computation();

  bc = get_barcode(s.get_barcode());
  BOOST_CHECK_EQUAL(bc.size(), 3);
  BOOST_CHECK_EQUAL(bc[0].size(), 4);
  BOOST_CHECK(bc[0][0] == (std::pair<T, T>(-1, inf)));
  BOOST_CHECK(bc[0][1] == (std::pair<T, T>(0, 1)));
  BOOST_CHECK(bc[0][2] == (std::pair<T, T>(1, 3)));
  BOOST_CHECK(bc[0][3] == (std::pair<T, T>(6, 6)));
  BOOST_CHECK_EQUAL(bc[1].size(), 1);
  BOOST_CHECK(bc[1][0] == (std::pair<T, T>(4, 4)));
  BOOST_CHECK_EQUAL(bc[2].size(), 0);

  s.push_to(Line<T>({2, 1, 0}));
  s.update_persistence_computation();

  bc = get_barcode(s.get_barcode());
  BOOST_CHECK_EQUAL(bc.size(), 3);
  BOOST_CHECK_EQUAL(bc[0].size(), 4);
  BOOST_CHECK(bc[0][0] == (std::pair<T, T>(1, inf)));
  BOOST_CHECK(bc[0][1] == (std::pair<T, T>(2, 3)));
  BOOST_CHECK(bc[0][2] == (std::pair<T, T>(3, 5)));
  BOOST_CHECK(bc[0][3] == (std::pair<T, T>(8, 8)));
  BOOST_CHECK_EQUAL(bc[1].size(), 1);
  BOOST_CHECK(bc[1][0] == (std::pair<T, T>(5, 6)));
  BOOST_CHECK_EQUAL(bc[2].size(), 0);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_vineyard, V, list_of_tested_variants2) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  Input<V> in;

  Slicer_t s(&in.cpx, &in.pers);
  test_slicer_vineyard(s);
  auto independentBackend = s.get_persistence_algorithm()->clone();
  Slicer independent(s);
  independent.set_persistence_algorithm(independentBackend.get());
  test_slicer_vineyard(independent);
}

template <class Slicer_t>
void test_slicer_rep_cycles(Slicer_t& s) {
  using Cycle = typename Slicer_t::Cycle;

  s.set_slice({0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13});
  s.initialize_persistence_computation(false);

  std::vector<std::vector<Cycle>> cycles = s.get_representative_cycles();

  BOOST_CHECK_EQUAL(cycles.size(), 3);

  BOOST_CHECK_EQUAL(cycles[0].size(), 5);
  BOOST_CHECK(cycles[0][0] == Cycle({0}));
  BOOST_CHECK(cycles[0][1] == Cycle({0, 1}));
  BOOST_CHECK(cycles[0][2] == Cycle({0, 2}));
  BOOST_CHECK(cycles[0][3] == Cycle({0, 3}));
  BOOST_CHECK(cycles[0][4] == Cycle({0, 4}));

  BOOST_CHECK_EQUAL(cycles[1].size(), 3);
  BOOST_CHECK(cycles[1][0] == Cycle({5, 6, 7}));
  BOOST_CHECK(cycles[1][1] == Cycle({8, 9, 10}));
  BOOST_CHECK(cycles[1][2] == Cycle({6, 9, 11}));

  BOOST_CHECK_EQUAL(cycles[2].size(), 0);

  std::vector<Cycle> cyclesDim = s.get_representative_cycles_in_dim(0, false);

  BOOST_CHECK_EQUAL(cyclesDim.size(), 5);
  BOOST_CHECK(cyclesDim[0] == Cycle({0}));
  BOOST_CHECK(cyclesDim[1] == Cycle({0, 1}));
  BOOST_CHECK(cyclesDim[2] == Cycle({0, 2}));
  BOOST_CHECK(cyclesDim[3] == Cycle({0, 3}));
  BOOST_CHECK(cyclesDim[4] == Cycle({0, 4}));

  cyclesDim = s.get_representative_cycles_in_dim(1, false);

  BOOST_CHECK_EQUAL(cyclesDim.size(), 3);
  BOOST_CHECK(cyclesDim[0] == Cycle({5, 6, 7}));
  BOOST_CHECK(cyclesDim[1] == Cycle({8, 9, 10}));
  BOOST_CHECK(cyclesDim[2] == Cycle({6, 9, 11}));

  cyclesDim = s.get_representative_cycles_in_dim(2, false);

  BOOST_CHECK_EQUAL(cyclesDim.size(), 0);

  BOOST_CHECK((s.get_most_persistent_cycle(0, false) == Cycle({0})));
  BOOST_CHECK((s.get_most_persistent_cycle(1, false) == Cycle({6, 9, 11})));
  BOOST_CHECK((s.get_most_persistent_cycle(2, false) == Cycle()));

  BOOST_CHECK((s.get_n_most_persistent_cycles(0, 1, false)[0] == Cycle({0})));
  BOOST_CHECK((s.get_n_most_persistent_cycles(1, 1, false)[0] == Cycle({6, 9, 11})));
  BOOST_CHECK((s.get_n_most_persistent_cycles(2, 1, false).empty()));

  std::vector<Cycle> persCycles = s.get_n_most_persistent_cycles(0, 3, false);
  BOOST_CHECK_EQUAL(persCycles.size(), 3);
  BOOST_CHECK(persCycles[0] == Cycle({0}));
  BOOST_CHECK(persCycles[1] == Cycle({0, 3}) || persCycles[1] == Cycle({0, 2}));  // same length
  BOOST_CHECK((persCycles[2] == Cycle({0, 2}) || persCycles[2] == Cycle({0, 3})) && persCycles[2] != persCycles[1]);

  persCycles = s.get_n_most_persistent_cycles(1, 3, false);
  BOOST_CHECK_EQUAL(persCycles.size(), 3);
  BOOST_CHECK(persCycles[0] == Cycle({6, 9, 11}));
  BOOST_CHECK(persCycles[1] == Cycle({5, 6, 7}));
  BOOST_CHECK(persCycles[2] == Cycle({8, 9, 10}));

  persCycles = s.get_n_most_persistent_cycles(2, 3, false);
  BOOST_CHECK_EQUAL(persCycles.size(), 0);
}

template <class Slicer_t>
void test_slicer_rep_cycles2(Slicer_t& s) {
  using Cycle = typename Slicer_t::Cycle;

  s.set_slice({0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14});
  s.initialize_persistence_computation(false);

  BOOST_CHECK((s.get_most_persistent_cycle(0, true) == Cycle({0})));
  BOOST_CHECK((s.get_most_persistent_cycle(1, true) == Cycle({5, 6, 7})));
  BOOST_CHECK((s.get_most_persistent_cycle(2, true) == Cycle()));

  BOOST_CHECK((s.get_n_most_persistent_cycles(0, 1, false)[0] == Cycle({0})));
  BOOST_CHECK((s.get_n_most_persistent_cycles(1, 1, false)[0] == Cycle({5, 6, 7})));
  BOOST_CHECK((s.get_n_most_persistent_cycles(2, 1, false).empty()));

  std::vector<Cycle> persCycles = s.get_n_most_persistent_cycles(0, 3, true);
  BOOST_CHECK_EQUAL(persCycles.size(), 3);
  BOOST_CHECK(persCycles[0] == Cycle({0}));
  BOOST_CHECK(persCycles[1] == Cycle({0, 3}) || persCycles[1] == Cycle({0, 2}));  // same length
  BOOST_CHECK((persCycles[2] == Cycle({0, 2}) || persCycles[2] == Cycle({0, 3})) && persCycles[2] != persCycles[1]);

  persCycles = s.get_n_most_persistent_cycles(1, 3, true);
  BOOST_CHECK_EQUAL(persCycles.size(), 3);
  BOOST_CHECK(persCycles[0] == Cycle({5, 6, 7}));
  BOOST_CHECK(persCycles[1] == Cycle({8, 9, 10}));
  BOOST_CHECK(persCycles[2] == Cycle({6, 9, 11}));

  persCycles = s.get_n_most_persistent_cycles(2, 3, true);
  BOOST_CHECK_EQUAL(persCycles.size(), 0);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(slicer_rep_cycles, V, list_of_tested_variants2) {
  using Slicer_t = Slicer<typename V::Complex::Filtration_value>;
  using Fil = typename V::Complex::Filtration_value;

  const auto cpx = build_rep_cycle_input_complex<Fil>();
  typename V::Persistence pers;
  Slicer_t s(&cpx, &pers);
  test_slicer_rep_cycles(s);
  auto independentBackend = s.get_persistence_algorithm()->clone();
  Slicer independent(s);
  independent.set_persistence_algorithm(independentBackend.get());
  test_slicer_rep_cycles(independent);

  const auto cpx2 = build_rep_cycle_input_complex2<Fil>();
  typename V::Persistence pers2;
  Slicer_t s2(&cpx2, &pers2);
  test_slicer_rep_cycles2(s2);
  auto independent2Backend = s2.get_persistence_algorithm()->clone();
  Slicer independent2(s2);
  independent2.set_persistence_algorithm(independent2Backend.get());
  test_slicer_rep_cycles2(independent2);
}

BOOST_AUTO_TEST_CASE(slicer_unsupported_rep_cycles) {
  const auto cpx = build_simple_input_complex<Flat_MFV>();
  Persistence_interface_cohomology<Flat_MFV> pers;
  Slicer slicer(&cpx, &pers);
  slicer.push_to({0, 1, 1});
  slicer.initialize_persistence_computation();

  BOOST_CHECK_THROW(slicer.get_representative_cycles(), std::logic_error);
  BOOST_CHECK_THROW(slicer.get_representative_cycles_in_dim(1), std::logic_error);
  BOOST_CHECK_THROW(slicer.get_most_persistent_cycle(), std::logic_error);
  BOOST_CHECK_THROW(slicer.get_n_most_persistent_cycles(1, 2), std::logic_error);
}
