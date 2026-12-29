//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#ifndef DSEAMS_OXYGEN_NAMES_HPP
#define DSEAMS_OXYGEN_NAMES_HPP

#include <cctype>
#include <set>
#include <string>
#include <string_view>

namespace sinp {

// Whether a name is one of oxygen: O, the water names OW and OH, and the types
// of the Universal Force Field, which begin with O_. Upper and lower case are
// alike.
inline bool namesOxygen(std::string_view name) {
  if (name.empty() || (name[0] != 'O' && name[0] != 'o')) {
    return false;
  }
  if (name.size() == 1 || name[1] == '_') {
    return true;
  }
  const int second = std::toupper(static_cast<unsigned char>(name[1]));
  return name.size() == 2 && (second == 'W' || second == 'H');
}

// The oxygens of a frame whose types are free numbers, as those of LAMMPS are,
// when the caller asks for no type: the atoms with a name of oxygen, else the
// atoms of type 2, else those of type 1.
class OxygenGuess {
public:
  // Every atom of the frame passes here before keeps() is asked.
  void see(int type, bool named) {
    two_ = two_ || type == 2;
    if (named) {
      types_.insert(type);
    }
  }

  bool keeps(int type, bool named) const {
    return types_.empty() ? type == (two_ ? 2 : 1) : named;
  }

  // Why the guess gives no one species, or an empty text. An analysis takes the
  // atoms of a guess as one species, and several types are several.
  std::string refusal() const {
    if (types_.size() < 2) {
      return {};
    }
    std::string text = "the atoms named oxygen have the types ";
    const char *comma = "";
    for (const int type : types_) {
      text += comma + std::to_string(type);
      comma = ", ";
    }
    return text + "; ask for one type";
  }

private:
  bool two_ = false;
  std::set<int> types_; // of the atoms with a name of oxygen
};

} // namespace sinp

#endif // DSEAMS_OXYGEN_NAMES_HPP
