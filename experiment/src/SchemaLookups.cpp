// Lookups in a record kind, a validated record and a validation's result (Schema.h).  Split from Schema.cpp, which
// holds the record kinds and their fields.
#include "azure2/experiment/Schema.h"

#include <string>
#include <vector>

namespace azure2 {
namespace experiment {

const FieldDef *RecordKind::Find(const std::string &key) const {
  for (const FieldDef &f : fields)
    if (f.key == key) return &f;
  return nullptr;
}

bool ValidatedRecord::Has(const std::string &key) const { return Get(key) != nullptr; }

const Value *ValidatedRecord::Get(const std::string &key) const {
  for (const ValidatedField &f : fields)
    if (f.key == key) return &f.value;
  return nullptr;
}

std::vector<const Value *> ValidatedRecord::GetAll(const std::string &key) const {
  std::vector<const Value *> out;
  for (const ValidatedField &f : fields)
    if (f.key == key) out.push_back(&f.value);
  return out;
}

bool ValidationResult::Ok() const {
  for (const Diagnostic &d : diagnostics)
    if (d.severity == Severity::Error) return false;
  return true;
}

const ValidatedRecord *ValidationResult::Find(const std::string &name) const {
  for (const ValidatedRecord &r : records)
    if (r.name == name) return &r;
  return nullptr;
}

}  // namespace experiment
}  // namespace azure2
