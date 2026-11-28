#ifndef AZURE2_EXPERIMENT_PROJECTPATHEDITS_H
#define AZURE2_EXPERIMENT_PROJECTPATHEDITS_H

#include <string>

namespace azure2 {
namespace experiment {

/// `path` as read from the folder `fromDir` (it is relative), written relative to `toDir`; an absolute or empty path is
/// kept (ProjectPaths.h's rule of a project's paths).  Both folders absolute.
std::string RebasedPath(const std::string &path, const std::string &fromDir, const std::string &toDir);

/*!
 * The value `text` of field `key` of a record of `kind` (with the record's `quantity`, "" when unknown) with every
 * relative path it names read from `fromDir` and written relative to `toDir`: a field of type path, the file of a grid
 * (`file <path> ...`), a path part of a structured value (a reference cross section, a UDR file, a stopping table).
 * True when a path changed, with `out` the new text (its tokens as io::WriteTokens writes them, a path with a blank
 * quoted); false with `out` = `text` when nothing changed or the value does not read (the validator says why).  The
 * one rule of a project moved to another folder: the window's Save As (front::RebasePaths) and pyazr's save_fit
 * (snapshot.rebase_paths) both call it.
 */
bool RebaseFieldValue(const std::string &kind, const std::string &key, const std::string &text,
                      const std::string &quantity, const std::string &fromDir, const std::string &toDir,
                      std::string &out);

}  // namespace experiment
}  // namespace azure2

#endif
