#ifndef AZURE2_CAPTURECOLUMNS_H
#define AZURE2_CAPTURECOLUMNS_H

#include <cstddef>
#include <cstdint>
#include <list>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Constants.h"

class CompoundSystem;
class Config;
class Unit;
class WorkingCopy;
namespace azure2 {
struct ExitRow;
}

/*!
 * The external-capture amplitudes of earlier set-ups, a column at a time (docs/upgrade/external_capture.md): one
 * external pathway of one data segment or leaf at every point and sub-point of it.  The signature of an intEC file
 * covers the whole calculation, so a change of one partial wave of a hybrid potential discards every amplitude in it.
 * A column's key covers what that column depends on alone -- of a pair's potential, the partial waves it reads -- so
 * the others are taken from here.  The last kVersions versions of each column are kept: a finite-difference Jacobian
 * that moves one wave after the other, up and down, finds the unmoved columns at every step.
 *
 * Kept beside the intEC file as <file>.columns, binary, only for a model with partial waves in a hybrid potential
 * and only by runs that reuse integrals (pyazr, --capture-amplitudes).  They are read only with
 * Config::USE_PREVIOUS_INTEGRALS: a session that finds no intEC file, or recomputes on request, computes every column.
 */
class CaptureColumnStore {
 public:
  static constexpr std::size_t kVersions = 3;
  using Position = std::pair<uint32_t, uint32_t>;  ///< block (data segment or leaf), column in it

  /// The store a set-up uses, with the columns of `file` if it can be read; null where the columns do not apply.
  static std::shared_ptr<CaptureColumnStore> ForRun(const CompoundSystem &compound, const Config &configure,
                                                    const std::string &file);
  /// The name of the columns of an intEC file.
  static std::string Path(const std::string &integrals_file) { return integrals_file + ".columns"; }

  /// The column of `key` at `position`, or null; it becomes the most recent version there.
  const std::vector<complex> *Find(const Position &position, uint64_t key, std::size_t size);
  void Put(const Position &position, uint64_t key, std::vector<complex> values);
  /// Writes the positions this set-up used (others belong to another layout) to `file`; false when it failed.
  bool Save(const std::string &file) const;

  /// Whether columns of an earlier set-up were read.
  bool HasEarlier() const { return loaded_; }
  int reused() const { return reused_; }
  int computed() const { return computed_; }

 private:
  struct Column {
    uint64_t key;
    std::vector<complex> values;
  };
  struct Slot {
    bool used = false;
    std::list<Column> versions;  ///< the most recent first
  };
  void Load(const std::string &file);
  std::map<Position, Slot> slots_;
  int reused_ = 0, computed_ = 0;
  bool loaded_ = false;
};

/// The columns of one segment's (or leaf's) capture into one final state, during a set-up.
class CaptureColumnBlock {
 public:
  /// The amplitudes of one site; Find returns null for a column that has to be computed.
  struct Site {
    const CaptureColumnBlock *block;
    std::size_t at;
    const complex *Find(std::size_t column) const {
      const std::vector<complex> *values = block->known_[column];
      return values ? &(*values)[at] : nullptr;
    }
  };

  /// `store` may be null: every column is then computed and none kept.  `points` in the segment's order.
  CaptureColumnBlock(CaptureColumnStore *store, uint32_t block, WorkingCopy &data, const CompoundSystem &compound,
                     const Config &configure, int entrance, int final_group, int final_level,
                     const azure2::ExitRow &exit, std::vector<Unit *> points);
  bool active() const { return store_ != nullptr; }
  /// Of point i (1-based); its sub-point j is `at + j`.
  Site At(int i) const { return {this, store_ ? offsets_[i - 1] : 0}; }
  /// After the points were computed: hands the new columns to the store.
  void Keep();

 private:
  struct Index {
    int k, m;  ///< spin group and external pathway of the column, 1-based
    uint64_t key;
  };
  CaptureColumnStore *store_;
  uint32_t block_;
  WorkingCopy &data_;
  std::vector<Unit *> points_;
  std::vector<std::size_t> offsets_;
  std::size_t size_ = 0;
  std::vector<Index> columns_;
  std::vector<const std::vector<complex> *> known_;
};

#endif
