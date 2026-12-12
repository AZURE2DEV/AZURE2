#include "ChannelsModel.h"
#include "Notation.h"
#include "PairsModel.h"

ChannelsModel::ChannelsModel(QObject *parent) :
  QAbstractTableModel(parent) {
}

int ChannelsModel::rowCount(const QModelIndex &parent) const {
  Q_UNUSED(parent);
  return channelsList.size();
}

int ChannelsModel::columnCount(const QModelIndex &parent) const {
  Q_UNUSED(parent);
  return ColumnCount;
}

QVariant ChannelsModel::data(const QModelIndex &index, int role) const {
  if (!index.isValid()) return QVariant();

  if (index.row() >= channelsList.size() || index.row() < 0) return QVariant();

  if (role == Qt::DisplayRole) {
    ChannelsData channel = channelsList.at(index.row());
    if (index.column() == 1)
      return channel.levelIndex;
    else if (index.column() == 2) {
      // A channel whose pair is not (yet) in the pairs model -- the moment between the pairs and the channels of a
      // newly opened project with fewer pairs -- has no label; QList::at read past the list (AddressSanitizer,
      // heap-buffer-overflow in gui_levels, gui_forms, gui_polish, 2026-11-29).
      const QList<PairsData> pairs = pairsModel ? pairsModel->getPairs() : QList<PairsData>();
      if (channel.pairIndex < 0 || channel.pairIndex >= pairs.size()) return QString();
      PairsData pair = pairs.at(channel.pairIndex);
      if (channel.reducedWidth != 0.)
        return QString("<center><font style='font-weight:bold;'>%1</font></center>").arg(pairsModel->getParticleLabel(pair));
      else
        return QString("<center>%1</center>").arg(pairsModel->getParticleLabel(pair));
    } else if (index.column() == 3) {
      if (channel.reducedWidth != 0.)
        return QString("<center><font style='font-weight:bold;'>%1</font></center>").arg(getSpinLabel(channel));
      else
        return QString("<center>%1</center>").arg(getSpinLabel(channel));
    } else if (index.column() == 4) {
      if (channel.radType == 'P') {
        if (channel.reducedWidth != 0.)
          return QString("<center><font style='font-weight:bold;'>%1</font></center>").arg(channel.lValue);
        else
          return QString("<center>%1</center>").arg(channel.lValue);
      } else if (channel.radType == 'F') {
        if (channel.reducedWidth != 0.)
          return QString("<center><font style='font-weight:bold;'>F</font></center>");
        else
          return QString("<center>F</center>");
      } else if (channel.radType == 'G') {
        if (channel.reducedWidth != 0.)
          return QString("<center><font style='font-weight:bold;'>GT</font></center>");
        else
          return QString("<center>GT</center>");
      } else {
        if (channel.reducedWidth != 0.)
          return QString("<center><font style='font-weight:bold;'>%1%2</font></center>").arg(channel.radType).arg(channel.lValue);
        else
          return QString("<center>%1%2</center>").arg(channel.radType).arg(channel.lValue);
      }
    } else if (index.column() == 5)
      return channel.radType;
    else if (index.column() == 6)
      return QString::number(channel.reducedWidth, 'g', 8);
    else if (index.column() == MeaningColumn)  // drawn as rich text (μ [μ<sub>N</sub>]; LevelsTab's delegate)
      return notation::HasNotation(info_.value(index.row()).meaning) ? notation::Rich(info_.value(index.row()).meaning)
                                                                     : info_.value(index.row()).meaning;
    else if (index.column() == RatioColumn) {
      const double r = info_.contains(index.row()) ? info_.value(index.row()).ratio : -1;
      return r < 0 ? QString() : QString::number(r, 'g', 3);
    }
  } else if (role == Qt::ToolTipRole) {
    if (index.column() == 6 || index.column() == MeaningColumn) return info_.value(index.row()).tip;
    if (index.column() == RatioColumn)
      return tr("theta^2 = gamma^2 / gamma_W^2: the observed reduced width over the Wigner limit 3 hbar^2 / (2 mu a^2)");
  } else if (role == Qt::EditRole) {
    ChannelsData channel = channelsList.at(index.row());
    if (index.column() == 1)
      return channel.levelIndex;
    else if (index.column() == 2)
      return channel.pairIndex;
    else if (index.column() == 3)
      return channel.sValue;
    else if (index.column() == 4)
      return channel.lValue;
    else if (index.column() == 5)
      return channel.radType;
    else if (index.column() == 6)
      return channel.reducedWidth;
  } else if (role == Qt::TextAlignmentRole)
    return Qt::AlignCenter;
  else if (role == Qt::CheckStateRole && index.column() == 0) {
    ChannelsData channel = channelsList.at(index.row());
    if (channel.isFixed == 1)
      return Qt::Checked;
    else
      return Qt::Unchecked;
  }
  return QVariant();
}

QVariant ChannelsModel::headerData(int section, Qt::Orientation orientation, int role) const {
  if (role == Qt::ToolTipRole && orientation == Qt::Horizontal) {
    // what a newcomer asks of the columns, in one line each
    switch (section) {
      case 0: return tr("Fixed in a fit");
      case 3: return tr("Channel spin s");
      case 4: return tr("Orbital angular momentum ℓ (a photon channel: its multipolarity)");
      case 6: return tr("The channel's number: a partial width Γ (eV) above the pair's threshold, an ANC C "
                        "(fm^-1/2) below it, a photon width Γ (eV); the sign is the amplitude's");
      case MeaningColumn: return tr("What the value is, and its unit");
      case RatioColumn: return tr("θ² = γ²/γ_W²: the reduced width in units of the Wigner limit");
      default: return QVariant();
    }
  }
  if (role != Qt::DisplayRole) return QVariant();
  if (orientation == Qt::Horizontal) {
    switch (section) {
      case 0:
        return tr("Fix?");
      case 1:
        return tr("level");
      case 2:
        return tr("Channel\nPair");
      case 3:
        return tr("s");
      case 4:
        return QString::fromUtf8("\u2113");  // ℓ
      case 5:
        return tr("radiation type");
      case 6:
        return tr("Value");
      case MeaningColumn:
        return tr("Meaning");
      case RatioColumn:
        return tr("\u03b8\u00b2");
      default:
        return QVariant();
    }
  } else if (orientation == Qt::Vertical) {
    return section + 1;
  }
  return QVariant();
}

bool ChannelsModel::setData(const QModelIndex &index, const QVariant &value, int role) {
  if (index.isValid()) {
    if (role == Qt::EditRole) {
      int row = index.row();
      ChannelsData tempData = channelsList.value(row);
      if (index.column() == 0)
        tempData.isFixed = value.toInt();
      else if (index.column() == 1)
        tempData.levelIndex = value.toInt();
      else if (index.column() == 2)
        tempData.pairIndex = value.toInt();
      else if (index.column() == 3)
        tempData.sValue = value.toDouble();
      else if (index.column() == 4)
        tempData.lValue = value.toInt();
      else if (index.column() == 5)
        tempData.radType = value.toChar();
      else if (index.column() == 6)
        tempData.reducedWidth = value.toDouble();
      else
        return false;

      channelsList.replace(row, tempData);
      if (index.column() != 6) emit(dataChanged(index, index));
      else emit widthEdited();  // no dataChanged: the view keeps its selection while the width is typed
      return true;
    } else if (role == Qt::CheckStateRole) {
      int row = index.row();
      ChannelsData tempData = channelsList.value(row);
      if (index.column() == 0) {
        if (value == Qt::Checked)
          tempData.isFixed = 1;
        else
          tempData.isFixed = 0;
      } else
        return false;

      channelsList.replace(row, tempData);
      emit(dataChanged(index, index));
      return true;
    }
  }
  return false;
}

bool ChannelsModel::insertRows(int position, int rows, const QModelIndex &index) {
  Q_UNUSED(index);
  info_.clear();
  if (rows > 0) {
    beginInsertRows(QModelIndex(), position, position + rows - 1);
    for (int row = 0; row < rows; row++) {
      ChannelsData tempData = {0, -1, -1, 0.0, 0, 'P', 0.0};
      channelsList.insert(position, tempData);
    }
    endInsertRows();
  }
  return true;
}

bool ChannelsModel::removeRows(int position, int rows, const QModelIndex &index) {
  Q_UNUSED(index);
  info_.clear();
  if (rows > 0) {
    beginRemoveRows(QModelIndex(), position, position + rows - 1);
    for (int row = 0; row < rows; ++row) {
      channelsList.removeAt(position);
    }
    endRemoveRows();
  }
  return true;
}

Qt::ItemFlags ChannelsModel::flags(const QModelIndex &index) const {
  if (!index.isValid()) return Qt::ItemIsEnabled;
  if (index.column() == 0) return QAbstractTableModel::flags(index) | Qt::ItemIsUserCheckable;
  if (index.column() == 6) return QAbstractTableModel::flags(index) | Qt::ItemIsEditable;
  return QAbstractTableModel::flags(index);
}

bool ChannelsModel::isChannel(const ChannelsData &channel) const {
  bool foundChannel = false;
  for (int i = 0; i < channelsList.size(); i++) {
    ChannelsData tempChannel = channelsList.value(i);
    if (tempChannel.levelIndex == channel.levelIndex &&
        tempChannel.pairIndex == channel.pairIndex &&
        tempChannel.sValue == channel.sValue &&
        tempChannel.lValue == channel.lValue &&
        tempChannel.radType == channel.radType) {
      foundChannel = true;
      break;
    }
  }
  return foundChannel;
}

QString ChannelsModel::getSpinLabel(const ChannelsData &channel) const {
  if (((int)(channel.sValue * 2)) % 2 != 0 && channel.sValue != 0.)
    return QString("%1/2").arg((int)(channel.sValue * 2));
  else
    return QString("%1").arg(channel.sValue);
}

void ChannelsModel::setPairsModel(PairsModel *model) {
  pairsModel = model;
}

void ChannelsModel::setFileTokens(int row, const QStringList &tokens) {
  if (row >= 0 && row < channelsList.size()) channelsList[row].fileTokens = tokens;
}

void ChannelsModel::setInfo(int row, const Info &info) { info_[row] = info; }

void ChannelsModel::setChannels(const QList<ChannelsData> &channels) {
  info_.clear();
  if (!channelsList.isEmpty()) {
    beginRemoveRows(QModelIndex(), 0, channelsList.size() - 1);
    channelsList.clear();
    endRemoveRows();
  }
  if (!channels.isEmpty()) {
    beginInsertRows(QModelIndex(), 0, channels.size() - 1);
    channelsList = channels;
    endInsertRows();
  }
}
