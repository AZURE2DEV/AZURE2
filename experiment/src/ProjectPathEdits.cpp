// A project's paths read from another folder (ProjectPathEdits.h).
#include "azure2/experiment/ProjectPathEdits.h"

#include <filesystem>
#include <set>
#include <vector>

#include "azure2/experiment/Parsers.h"
#include "azure2/experiment/ProjectPaths.h"
#include "azure2/experiment/Quantities.h"
#include "azure2/experiment/Schema.h"
#include "azure2/io/RecordReader.h"

namespace azure2 {
namespace experiment {

namespace {

/// The paths a parsed value names: a path, a grid's file, and those of a structured value's parts.
void PathsOf(const Value &v, std::set<std::string> &out) {
  if (v.type == ValueType::Path && !v.word.empty()) out.insert(v.word);
  if (v.type == ValueType::Grid && !v.grid.path.empty()) out.insert(v.grid.path);
  for (const ValuePart &p : v.parts) PathsOf(p.value, out);
}

}  // namespace

std::string RebasedPath(const std::string &path, const std::string &fromDir, const std::string &toDir) {
  if (path.empty() || IsAbsolutePath(path)) return path;
  namespace fs = std::filesystem;
  const fs::path target = (fs::path(fromDir) / path).lexically_normal();
  const fs::path relative = target.lexically_relative(fs::path(toDir).lexically_normal());
  return relative.empty() ? target.generic_string() : relative.generic_string();
}

bool RebaseFieldValue(const std::string &kind, const std::string &key, const std::string &text,
                      const std::string &quantity, const std::string &fromDir, const std::string &toDir,
                      std::string &out) {
  out = text;
  const RecordKind *k = Schema::FindKind(kind);
  const FieldDef *f = k ? k->Find(key) : nullptr;
  if (!f) return false;
  std::string comment;
  std::vector<io::RecordDiagnostic> problems;
  std::vector<io::Token> tokens = io::Tokenize(text, 1, comment, problems);
  if (!problems.empty() || !comment.empty() || tokens.empty()) return false;
  std::vector<Diagnostic> diagnostics;
  ParseContext ctx;
  ctx.out = &diagnostics;
  ctx.base.recordKind = kind;
  ctx.base.field = key;
  ctx.quantity = quantity.empty() ? nullptr : FindQuantity(quantity);
  TokenCursor cur;
  cur.tokens = &tokens;
  cur.line = 1;
  cur.endCol = (int)text.size() + 1;
  Value value;
  if (!ParseValue(f->spec, cur, ctx, value) || !cur.AtEnd()) return false;
  std::set<std::string> paths;
  PathsOf(value, paths);
  bool changed = false;
  for (io::Token &t : tokens) {
    if (!paths.count(t.text)) continue;
    const std::string moved = RebasedPath(t.text, fromDir, toDir);
    if (moved == t.text) continue;
    t.text = moved;
    changed = true;
  }
  if (changed) out = io::WriteTokens(tokens);
  return changed;
}

}  // namespace experiment
}  // namespace azure2
