// The functions of the other pybind_*.cpp files that add their part to the module _azure2 (pybind_api.cpp calls them
// in PYBIND11_MODULE).
#pragma once
#include <pybind11/pybind11.h>

void BindPhysics(pybind11::module_ &m);  // pybind_physics.cpp: the free functions of physics/
void BindThm(pybind11::module_ &m);      // pybind_thm.cpp: <thm> blocks as the engine reads them
void BindSchema(pybind11::module_ &m);   // pybind_schema.cpp: the table of project format 3
void BindConvert(pybind11::module_ &m);  // pybind_convert.cpp: format-3 validation and the converter old -> format 3
void BindProject(pybind11::module_ &m);  // pybind_project.cpp: the project file as a document
void BindDescription(pybind11::module_ &m);  // pybind_describe.cpp: what pyazr.describe() and pyazr.kinds() read
void BindRecordFields(pybind11::module_ &m);  // pybind_records.cpp: the fields of the parameter and pair records
void BindPrecision(pybind11::module_ &m);  // pybind_precision.cpp: the x87 control words (a diagnostic, a test hook)
