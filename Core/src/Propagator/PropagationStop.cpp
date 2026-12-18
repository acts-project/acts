// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Propagator/PropagationStop.hpp"

namespace Acts {

std::ostream& operator<<(std::ostream& os, PropagationStop stop) {
  switch (stop) {
    case PropagationStop::endOfWorld:
      return os << "end of world";
    case PropagationStop::volumeConstraint:
      return os << "volume constraint";
    case PropagationStop::target:
      return os << "target";
    case PropagationStop::pathLimit:
      return os << "path limit";
  }
  return os << "unknown";
}

}  // namespace Acts
