// Test for link:base/disjoint_sets.ixx

import std;

import "gtest/gtest.h";

import principia.base.disjoint_sets;
import principia.base.not_null;

namespace principia {
namespace base {

using namespace principia::base::_disjoint_sets;
using namespace principia::base::_not_null;

namespace {

struct CountableInteger;

class CountableIntegerProperties final {
 public:
  explicit CountableIntegerProperties(int const cardinality)
      : cardinality(cardinality) {}

  void MergeWith(CountableIntegerProperties& other) {
    cardinality += other.cardinality;
    other.cardinality = -1;
  }

  int cardinality = -1;
};

using CountableIntegerSubset =
    Subset<CountableInteger, CountableIntegerProperties>;

struct Integer;

class IntegerProperties final {
 public:
  void MergeWith(IntegerProperties& other) {}
};

using IntegerSubset = Subset<Integer, IntegerProperties>;

struct Integer final {
  int value;
  IntegerSubset::Node subset_node;
};

struct CountableInteger final {
  int value;
  CountableIntegerSubset::Node subset_node;
};

}  // namespace

class DisjointSetsTest : public testing::Test {
 protected:
  DisjointSetsTest() {
    integers_.resize(50);
    countable_integers_.resize(50);
    for (int i = 0; i < 50; ++i) {
      integers_[i].value = i;
      countable_integers_[i].value = i;
      IntegerSubset::MakeSingleton(integers_[i]);
      CountableIntegerSubset::MakeSingleton(countable_integers_[i], 1);
    }
  }

  std::vector<Integer> integers_;
  std::vector<CountableInteger> countable_integers_;
};


template<>
not_null<IntegerSubset::Node*> IntegerSubset::Node::Get(Integer& element) {
  return &element.subset_node;
}

template<>
not_null<CountableIntegerSubset::Node*> CountableIntegerSubset::Node::Get(
    CountableInteger& element) {
  return &element.subset_node;
}

TEST_F(DisjointSetsTest, Congruence) {
  for (auto& left : integers_) {
    for (auto& right : integers_) {
      if (left.value % 5 == right.value % 5) {
        auto const unified = IntegerSubset::Unite(IntegerSubset::Find(left),
                                                  IntegerSubset::Find(right));
        EXPECT_EQ(unified, IntegerSubset::Find(left));
        EXPECT_EQ(unified, IntegerSubset::Find(right));
      }
    }
  }
  for (auto& i : integers_) {
    EXPECT_EQ(IntegerSubset::Find(integers_[i.value % 5]),
              IntegerSubset::Find(i));
  }

  for (auto& left : countable_integers_) {
    for (auto& right : countable_integers_) {
      if (left.value % 5 == right.value % 5) {
        CountableIntegerSubset::Unite(CountableIntegerSubset::Find(left),
                                      CountableIntegerSubset::Find(right));
      }
    }
  }
  for (auto& i : countable_integers_) {
    EXPECT_EQ(10, CountableIntegerSubset::Find(i).properties().cardinality);
  }
}

}  // namespace base
}  // namespace principia
