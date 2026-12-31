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

#ifndef SEAMS_SEAMS_INPUT_H_
#define SEAMS_SEAMS_INPUT_H_

#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <memory>
#include <mol_sys.hpp>
#include <ring.hpp>
#include <string>
#include <unordered_map>
#include <vector>

#include <sys/stat.h>
#include <sys/types.h>

#include <filesystem>

/** @file seams_input.hpp
 *  @brief File for functions that read in files).
 */

/**
 *  @addtogroup sinp
 *  @{
 */

/** @brief Functions for the d-SEAMS readers.
 *  @details This namespace contains functions that are used for reading in the
 *   formats supported by d-SEAMS. LAMMPS trajectory files and XYZ files are
 * supported. Use LAMMPS trajectory files when possible because simulation box
 * dimensions are not normally present in XYZ
 * files, and many analyses may fail without the correct box dimensions.
 *
 * ### Changelog ###
 *
 * - Amrita Goswami [amrita16thaug646@gmail.com]; date modified: Dec 26, 2019
 * - Rohit Goswami [rog32@hi.is]; date modified: Mar 20, 2021
 */

namespace sinp {

//! Get file list inside the input folder
std::vector<std::string> getInpFileList(std::string inputFolder);

//! Number of ITEM: TIMESTEP frames in a LAMMPS dump, or 0 if the file
//! cannot be read. The first full count per path walks the file once
//! and later reads seek, matching chemfiles Trajectory::nsteps and
//! readcon's frame-offset table. Sequential load_frame walks reuse a
//! live read position the way LAMMPS ReaderNative does on rerun.
int nLammpsFrames(const std::string &filename);

//! Drop a cached dump session (tests that rewrite a path in place).
void dropLammpsDumpIndex(const std::string &filename);

//! Text of the exception being handled. Call from a catch
//! clause. A std::exception yields what(); anything else is unnamed.
std::string currentExceptionText();

//! The text for a frame that cannot be read: its number, its file and why.
std::string unreadFrame(int frame, const std::string &filename, const std::string &why);

//! Call fn(frame, cloud) for each frame from max(first, 1) to last
//! (1-based, inclusive) that falls to part of parts. last <= 0 means every
//! ITEM: TIMESTEP. Frames are dealt in rounds of parts, in serpentine order
//! (part p takes slot p of even rounds and slot parts - 1 - p of odd ones),
//! so a cost that drifts or alternates along the run reaches every part.
//! typeFilter <= 0 keeps every atom. nThreads <= 0 uses the OpenMP default;
//! 1 is serial. Each worker opens its own handle and seeks the shared
//! offset table. Incremental RingUpdater / AffiliationUpdater state
//! cannot be shared across workers: with nThreads 1 the frames arrive in
//! order on one thread and may carry it, otherwise use the batch
//! classifiers.
void forEachLammpsFrame(
    const std::string &filename, int first, int last, int typeFilter,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn,
    int nThreads = 0, int part = 0, int parts = 1);

//! The oxygens of frame `frame` (1-based) of a LAMMPS dump, for a caller that
//! names no type. They are the atoms whose element column names an oxygen: O,
//! OW, OH, or a type of the Universal Force Field such as O_3, in upper or lower
//! case. When no atom has such a name they are the atoms of type 2, or those of
//! type 1 when no atom has type 2. Returns false, with an empty cloud and a
//! message on standard error, when the file has no such frame. Throws where
//! readLammpsTrj does, and a std::runtime_error when the atoms named oxygen
//! have several types, because an analysis takes this cloud as one species.
bool readDefaultOxygen(const std::string &filename, int frame,
                       molSys::PointCloud<molSys::Point<double>, double> &yCloud);

//! Whether frame `frame` (1-based) of a LAMMPS dump has an element column, whose
//! names readDefaultOxygen goes by. False when the file has no such frame.
bool dumpNamesElements(const std::string &filename, int frame);

//! Frame targetFrame (1-based, a frame number and not a timestep) of a
//! LAMMPS dump, every atom. The frame is built in the storage of yCloud and
//! handed back as the result, so yCloud holds no atoms after the call:
//! cloud = readLammpsTrj(path, frame, cloud) reuses the storage of cloud.
//! An atom line without a number in a column that the reader uses is left
//! out, with a message on standard error. A frame with too few atom lines,
//! or whose header names no type or no coordinate column, throws a
//! std::runtime_error. A frame with the box of dump_modify triclinic/general
//! is turned into the one that LAMMPS runs in, a along x and b in the xy
//! plane. The next two readers do the same.
[[nodiscard]] molSys::PointCloud<molSys::Point<double>, double>
readLammpsTrj(std::string filename, int targetFrame,
              molSys::PointCloud<molSys::Point<double>, double> &yCloud,
              bool isSlice = false,
              std::array<double, 3> coordLow = std::array<double, 3>{0, 0, 0},
              std::array<double, 3> coordHigh = std::array<double, 3>{0, 0, 0});

//! One LAMMPS dump frame, one atom type. The type argument is any
//! LAMMPS type (the O in the name is historical). If isSlice is true,
//! each kept point gets inSlice set; atoms outside the box stay in
//! the cloud. nop is the type-filtered count.
[[nodiscard]] molSys::PointCloud<molSys::Point<double>, double> readLammpsTrjO(
    std::string filename, int targetFrame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeO,
    bool isSlice = false,
    std::array<double, 3> coordLow = std::array<double, 3>{0, 0, 0},
    std::array<double, 3> coordHigh = std::array<double, 3>{0, 0, 0});

//! One LAMMPS dump frame, one atom type, dropping atoms outside the
//! slice when isSlice is true. nop is the kept count. An axis with
//! lo == hi is unconstrained.
[[nodiscard]] molSys::PointCloud<molSys::Point<double>, double> readLammpsTrjreduced(
    std::string filename, int targetFrame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeI,
    bool isSlice = false,
    std::array<double, 3> coordLow = std::array<double, 3>{0, 0, 0},
    std::array<double, 3> coordHigh = std::array<double, 3>{0, 0, 0});

//! The first frame of an XYZ file. Its comment line can name the cell with
//! Lattice= and Origin=, and the columns of the atom lines with Properties=.
//! Without such a list an atom line is a name and a place. The types number the
//! names in the order of their first appearance, and a name that is a number has
//! type 1. A frame without a cell gets the extent of its atoms as its box.
//! Throws a std::runtime_error for a file that is no XYZ file, for a lattice
//! that is not a cell with a along x and b in the xy plane, and for a list of
//! columns without a place.
molSys::PointCloud<molSys::Point<double>, double> readXYZ(std::string filename);

//! Reads bonds into a vector of vectors from a file with a specific format
std::vector<std::vector<int>> readBonds(std::string filename);

//! Number of steps chemfiles can read, or -1 when chemfiles is off
//! or the file is not a trajectory it knows. seams_lang calls this
//! with or without chemfiles.
int chemfilesSteps(const std::string &filename);

//! Name-based filtering and species overrides for chemfiles input.
//! Include lists are ORed within a category and ANDed between residue
//! and atom categories. Exclusions take precedence. typeMap is consulted
//! before chemfiles element inference.
struct ChemfilesLoadOptions {
  std::vector<std::string> residueNames;
  std::vector<std::string> excludedResidueNames;
  std::vector<std::string> atomNames;
  std::vector<std::string> excludedAtomNames;
  std::unordered_map<std::string, int> typeMap;
};

#ifdef SEAMS_HAS_CHEMFILES
//! How one chemfiles step is turned into a cloud.
//! typeFilter > 0 keeps that species number. guessOxygen keeps the atoms whose
//! element or species is 8. A frame with elements and without an oxygen keeps
//! every atom, and one without elements goes by the types, 2 and then 1. The
//! types of a LAMMPS dump or data file are free numbers, so its atoms go by
//! their names and then by these types, as readDefaultOxygen does. selection is
//! a chemfiles selection; it is applied to the frame as the file has it, before
//! the type filter.
struct ChemfilesRead {
  int frame = 1;
  int typeFilter = -1;
  bool guessOxygen = false;
  std::string selection;
  ChemfilesLoadOptions load;
};

//! One step of a file that chemfiles can open. A step past the end or one that
//! chemfiles cannot read gives an empty cloud. A step whose guessed oxygens have
//! several types throws a std::runtime_error, and so does one of a compressed
//! LAMMPS dump (run.lammpstrj.gz) with a tilted cell: chemfiles takes the bound
//! spans for the edges of such a cell, and only the text of a dump can tell them.
//! A step of an XYZ file has the cell and the columns that its comment line
//! names, as in readXYZ, and throws when they cannot be followed. A step of any
//! other file can keep its cell turned against the axes, as in a DCD file of
//! CHARMM. The cell is turned to have a along x and b in the xy plane, and the
//! atoms with it.
molSys::PointCloud<molSys::Point<double>, double>
readChemfiles(std::string filename,
              molSys::PointCloud<molSys::Point<double>, double> &yCloud,
              const ChemfilesRead &request);

//! typeFilter -1 keeps every atom. Positive values keep that species.
molSys::PointCloud<molSys::Point<double>, double>
readChemfiles(std::string filename, int targetFrame,
              molSys::PointCloud<molSys::Point<double>, double> &yCloud,
              int typeFilter = -1);

//! Steps [first, last] (1-based, inclusive; last <= 0 is the end) of one
//! open chemfiles trajectory, in order. typeFilter -1 keeps every atom.
//! Each cloud matches readChemfiles(filename, frame, cloud, typeFilter).
//! A file or a first step chemfiles cannot read gives one empty cloud at frame
//! first. A later step it cannot read ends the walk with a std::runtime_error
//! that names the frame, and so does any step that readChemfiles throws for. An
//! exception of fn ends the walk and goes to the caller.
void forEachChemfilesStep(
    const std::string &filename, int first, int last, int typeFilter,
    const ChemfilesLoadOptions &options,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn);

void forEachChemfilesStep(
    const std::string &filename, int first, int last, int typeFilter,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn);

//! Walk [first, last] through a chemfiles trajectory. Returns false for a
//! CON path or a file chemfiles does not open, so the caller can use
//! another reader. part/parts keep one slice of the range.
bool forEachChemfilesFrame(
    const std::string &filename, int first, int last, int typeI,
    const std::string &selection, int part, int parts,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn);
#endif

//! Postprocessing entry. CON stays on readcon. Every other file goes
//! through chemfiles when that library is linked. typeI follows the
//! CLI: negative keeps every atom, positive keeps one species, zero
//! guesses oxygen (readDefaultOxygen for a LAMMPS dump). A CON frame that is
//! not in the file, or that cannot be read, throws std::runtime_error with the
//! reason, and so do a frame of a compressed LAMMPS dump with a tilted cell and
//! an XYZ frame whose comment line names a lattice or columns that cannot be
//! followed. The cell has a along x and b in the xy plane: where a file keeps it
//! otherwise, the cell and the atoms are turned there.
molSys::PointCloud<molSys::Point<double>, double>
openFrame(const std::string &filename, int frame, int typeI,
          const std::string &selection = {},
          const ChemfilesLoadOptions &options = {});

#ifdef SEAMS_HAS_READCON
//! Read a .con file through readcon-core. The cell lengths and angles
//! become the minimage CON box, stored as the dump box the rest of the
//! engine already hands to linkcell. A frame that is not in the file, or that
//! cannot be read, gives an empty cloud and a message on standard error.
molSys::PointCloud<molSys::Point<double>, double>
readCon(std::string filename, int targetFrame,
        molSys::PointCloud<molSys::Point<double>, double> &yCloud);

//! Read frame frameNo (1-based) of a .con file into yCloud. Returns false,
//! with yCloud empty, when the file ends before it. Throws std::runtime_error
//! with the reason when the file or the frame cannot be read. A file that is
//! read again and again stays mapped, with the places of its frames, until it
//! changes.
bool loadConFrame(const std::string &filename, int frameNo,
                  molSys::PointCloud<molSys::Point<double>, double> &yCloud);

//! Number of frames in a .con file, found from the line counts in their
//! headers: a frame counts whether or not its numbers can be read. A last frame
//! that the end of the file cuts off does not count. Throws std::runtime_error
//! with the reason for a file without a whole frame, and for a header that
//! cannot be read when text is left behind it.
int nConFrames(const std::string &filename);

//! Frames [first, last] (1-based, inclusive; last <= 0 is the end) of one
//! open readcon iterator, in order. Each cloud matches readCon for that
//! frame. A file or a first frame readcon cannot read gives one empty cloud at
//! frame first. A later frame it cannot read ends the walk with a
//! std::runtime_error that names the frame. An exception of fn ends the walk
//! and goes to the caller.
void forEachConFrame(
    const std::string &filename, int first, int last,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn);

#ifdef SEAMS_HAS_READCON_DB
//! Append one CON path to a readcon-db corpus. A directory that holds
//! shards.json is a campaign root: the frame is stored in
//! shard_XXXX with XXXX = trajId % n_shards. Returns the number of
//! frames written, or -1.
int ingestConCorpus(const std::string &corpus, std::uint64_t trajId,
                    const std::string &conPath);

//! Select a campaign corpus and decode the hit with readcon-core.
//! symbol and formula empty means no filter on that field. targetFrame
//! is 1-based among the hits, ordered by trajectory id then frame index.
//! A sharded root is searched across every shard that has data.mdb.
molSys::PointCloud<molSys::Point<double>, double>
readConCorpus(const std::string &corpus, const std::string &symbol,
              const std::string &formula, int targetFrame,
              molSys::PointCloud<molSys::Point<double>, double> &yCloud);
#endif
#endif

//! True when each component lies in [lo, hi], or that axis has lo == hi
//! (unconstrained). ([0,0,0], [50,0,0]) is x in [0, 50], y and z open.
inline bool atomInSlice(double x, double y, double z,
                        std::array<double, 3> coordLow,
                        std::array<double, 3> coordHigh) {
  int flag = 0; //! If this is 3 then the particle is inside the volume slice

  if (((x >= coordLow[0]) && (x <= coordHigh[0])) ||
      coordLow[0] == coordHigh[0]) {
    flag++;
  }
  if (((y >= coordLow[1]) && (y <= coordHigh[1])) ||
      coordLow[1] == coordHigh[1]) {
    flag++;
  }
  if (((z >= coordLow[2]) && (z <= coordHigh[2])) ||
      coordLow[2] == coordHigh[2]) {
    flag++;
  }

  if (flag == 3) {
    return true;
  } else {
    return false;
  }
}

} // namespace sinp

/** @} */
#endif //// SEAMS_SEAMS_INPUT_H_
