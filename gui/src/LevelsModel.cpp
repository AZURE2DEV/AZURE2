#include "LevelsModel.h"

#include <QColor>
#include <cmath>

LevelsModel::LevelsModel(QObject *parent) :
  QAbstractTableModel(parent) {
}

int LevelsModel::rowCount(const QModelIndex &parent) const {
  Q_UNUSED(parent);
  return levelsList.size();
}

int LevelsModel::columnCount(const QModelIndex &parent) const {
  Q_UNUSED(parent);
  return LevelsData::SIZE;
}

QVariant LevelsModel::data(const QModelIndex &index, int role) const {
  if (!index.isValid()) return QVariant();

  if (index.row() >= levelsList.size() || index.row() < 0) return QVariant();

  if (role == Qt::DisplayRole) {
    LevelsData level = levelsList.at(index.row());
    if (index.column() == 2)
      return getSpinLabel(level);
    else if (index.column() == 3)
      return level.piValue;
    else if (index.column() == 4)
      return level.energy;
    else if (index.column() == NucleusColumn)
      return level.hasNucleus() ? PairsModel::nucleusLabel(level.nucleus()) : QString();
  } else if (role == Qt::EditRole) {
    LevelsData level = levelsList.at(index.row());
    if (index.column() == 2)
      return level.jValue;
    else if (index.column() == 3)
      return level.piValue;
    else if (index.column() == 4)
      return level.energy;
    else if (index.column() == NucleusColumn)
      return QString("%1 %2").arg(level.nucZ).arg(level.nucA);
  } else if (role == Qt::TextAlignmentRole)
    return Qt::AlignCenter;
  else if (role == Qt::ToolTipRole || role == Qt::BackgroundRole) {
    const QString mark = markOf(index.row());
    if (mark.isEmpty()) return QVariant();
    if (role == Qt::ToolTipRole) return mark;
    return QColor(255, 176, 0, 90);  // amber over the theme's base: a warning, not an error
  }
  else if (role == Qt::CheckStateRole && (index.column() == 0 || index.column() == 1)) {
    LevelsData level = levelsList.at(index.row());
    if (index.column() == 0) {
      if (level.isActive == 1)
        return Qt::Checked;
      else
        return Qt::Unchecked;
    } else {
      if (level.isFixed == 1)
        return Qt::Checked;
      else
        return Qt::Unchecked;
    }
  }
  return QVariant();
}

QVariant LevelsModel::headerData(int section, Qt::Orientation orientation, int role) const {
  if (role != Qt::DisplayRole) return QVariant();
  if (orientation == Qt::Horizontal) {
    switch (section) {
      case 0:
        return tr("Include?");
      case 1:
        return tr("Fix?");
      case 2:
        return tr("Level\nSpin");
      case 3:
        return tr("Parity");
      case 4:
        return tr("Energy\n[MeV]");
      case NucleusColumn:
        return tr("Compound\nNucleus");
      default:
        return QVariant();
    }
  } else if (orientation == Qt::Vertical) {
    return section + 1;
  }
  return QVariant();
}

bool LevelsModel::setData(const QModelIndex &index, const QVariant &value, int role) {
  if (index.isValid()) {
    if (role == Qt::EditRole) {
      int row = index.row();
      LevelsData tempData = levelsList.value(row);
      if (index.column() == 0)
        tempData.isActive = value.toInt();
      else if (index.column() == 1)
        tempData.isFixed = value.toInt();
      else if (index.column() == 2)
        tempData.jValue = value.toDouble();
      else if (index.column() == 3)
        tempData.piValue = value.toInt();
      else if (index.column() == 4)
        tempData.energy = value.toDouble();
      else if (index.column() == NucleusColumn) {
        // "Z A", the EditRole form
        QStringList parts = value.toString().split(' ', Qt::SkipEmptyParts);
        if (parts.size() != 2) return false;
        tempData.nucZ = parts[0].toInt();
        tempData.nucA = parts[1].toInt();
      } else
        return false;

      levelsList.replace(row, tempData);
      emit(dataChanged(index, index));
      return true;
    } else if (role == Qt::CheckStateRole) {
      int row = index.row();
      LevelsData tempData = levelsList.value(row);
      if (index.column() == 0) {
        if (value == Qt::Checked)
          tempData.isActive = 1;
        else
          tempData.isActive = 0;
      } else if (index.column() == 1) {
        if (value == Qt::Checked)
          tempData.isFixed = 1;
        else
          tempData.isFixed = 0;
      } else
        return false;

      levelsList.replace(row, tempData);
      emit(dataChanged(index, index));
      return true;
    }
  }
  return false;
}

bool LevelsModel::insertRows(int position, int rows, const QModelIndex &index) {
  Q_UNUSED(index);
  if (rows > 0) {
    beginInsertRows(QModelIndex(), position, position + rows - 1);
    for (int row = 0; row < rows; row++) {
      LevelsData tempData = {1, 0, 0.0, -1, 0.0};
      levelsList.insert(position, tempData);
    }
    endInsertRows();
  }
  return true;
}

bool LevelsModel::removeRows(int position, int rows, const QModelIndex &index) {
  Q_UNUSED(index);
  if (rows > 0) {
    beginRemoveRows(QModelIndex(), position, position + rows - 1);
    for (int row = 0; row < rows; ++row) {
      levelsList.removeAt(position);
    }
    endRemoveRows();
  }
  return true;
}

Qt::ItemFlags LevelsModel::flags(const QModelIndex &index) const {
  if (!index.isValid()) return Qt::ItemIsEnabled;
  if (index.column() == 0 || index.column() == 1) return QAbstractTableModel::flags(index) | Qt::ItemIsUserCheckable;
  // J^pi and E are edited in place (the tab checks the value: docs/upgrade/qt_gui.md section 11.2)
  if (index.column() == 2 || index.column() == 4) return QAbstractTableModel::flags(index) | Qt::ItemIsEditable;
  return QAbstractTableModel::flags(index);
}

int LevelsModel::isLevel(const LevelsData &level) const {
  int foundLevel = -1;
  for (int i = 0; i < levelsList.size(); i++) {
    LevelsData tempLevel = levelsList.value(i);
    if (tempLevel.jValue == level.jValue &&
        tempLevel.piValue == level.piValue &&
        tempLevel.energy == level.energy &&
        (!tempLevel.hasNucleus() || !level.hasNucleus() || tempLevel.nucleus() == level.nucleus())) {
      foundLevel = i;
      break;
    }
  }
  return foundLevel;
}

QString LevelsModel::getSpinLabel(const LevelsData &level) const {
  QString tempSpin;
  if (((int)(level.jValue * 2)) % 2 != 0 && level.jValue != 0.)
    tempSpin = QString("%1/2").arg((int)(level.jValue * 2));
  else
    tempSpin = QString("%1").arg(level.jValue);
  // Superscript plus/minus (U+207A/B), as in the Add/Edit Level dialog.
  return tempSpin + (level.piValue == -1 ? QString(QChar(0x207B)) : QString(QChar(0x207A)));
}

void LevelsModel::setFileId(int row, int fileId) {
  if (row < 0 || row >= levelsList.size()) return;
  LevelsData tempData = levelsList.value(row);
  tempData.fileId = fileId;
  levelsList.replace(row, tempData);
}

void LevelsModel::setNucleus(int row, const Nucleus &nucleus) {
  if (row < 0 || row >= levelsList.size()) return;
  LevelsData tempData = levelsList.value(row);
  tempData.nucZ = nucleus.Z;
  tempData.nucA = nucleus.A;
  levelsList.replace(row, tempData);
  emit(dataChanged(index(row, NucleusColumn), index(row, NucleusColumn)));
}

void LevelsModel::setLevels(const QList<LevelsData> &levels) {
  if (!levelsList.isEmpty()) {
    beginRemoveRows(QModelIndex(), 0, levelsList.size() - 1);
    levelsList.clear();
    endRemoveRows();
  }
  if (!levels.isEmpty()) {
    beginInsertRows(QModelIndex(), 0, levels.size() - 1);
    levelsList = levels;
    endInsertRows();
  }
}

void LevelsModel::setMarks(const QList<LevelMark> &marks) {
  // no dataChanged: the window takes that signal as an edit of the levels (modified mark, undo); the tab repaints
  // its view (LevelsTab::setLevelMarks)
  marks_ = marks;
}

QString LevelsModel::markOf(int row) const {
  if (row < 0 || row >= levelsList.size()) return QString();
  const LevelsData &level = levelsList.at(row);
  for (const LevelMark &m : marks_)
    if (std::fabs(level.jValue - m.J) < 1e-6 && level.piValue == m.parity &&
        std::fabs(level.energy - m.energy) <= 1e-9 * std::max(1.0, std::fabs(m.energy)))
      return m.text;
  return QString();
}
