#pragma once

import "gtest/gtest.h";
import "testing_utilities/matchers.hpp";

ACTION_P(AppendToDiscreteTrajectories, degrees_of_freedom) {
  for (auto const& trajectory : arg0) {
    EXPECT_OK(trajectory->Append(arg2, degrees_of_freedom));
  }
}

ACTION_P2(AppendToDiscreteTrajectories, time, degrees_of_freedom) {
  for (auto const& trajectory : arg0) {
    EXPECT_OK(trajectory->Append(time, degrees_of_freedom));
  }
}

ACTION_P(AppendToDiscreteTrajectory, degrees_of_freedom) {
  EXPECT_OK(arg0->Append(arg2, degrees_of_freedom));
}

ACTION_P2(AppendToDiscreteTrajectory, time, degrees_of_freedom) {
  EXPECT_OK(arg0->Append(time, degrees_of_freedom));
}

ACTION_P3(AppendToDiscreteTrajectory, trajectory, time, degrees_of_freedom) {
  // The extra level of indirection is useful for tests that get a pointer to a
  // trajectory and squirrel it away using `SaveArg<N>`.
  EXPECT_OK((*trajectory)->Append(time, degrees_of_freedom));
}

ACTION_P(AppendPointsToDiscreteTrajectory, trajectory) {
  for (auto const& [time, degrees_of_freedom] : *trajectory) {
    EXPECT_OK(arg0->Append(time, degrees_of_freedom));
  }
}
