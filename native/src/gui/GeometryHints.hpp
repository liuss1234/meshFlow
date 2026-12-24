#pragma once
// Local metadata beside the executable, never loaded from a CAD directory. No size,
// program, boundary condition or engine may be specified by this file.
#include "meshflow/geometry.hpp"
#include <QCoreApplication>
#include <QCryptographicHash>
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QStringList>
#include <map>
#include <set>

namespace cad_hint {
struct Region { QString name; QStringList faces; QString layout; };
using Regions = std::map<int,Region>;

// Call in the import worker, not in the region dialog or the size panel.
inline QString fingerprint(const QString& path) {
  QFile file(path);
  QCryptographicHash hash(QCryptographicHash::Sha256);
  if (!file.open(QIODevice::ReadOnly) || file.size()<=0 || !hash.addData(&file)) return {};
  return QString::fromLatin1(hash.result().toHex());
}

// The same source bytes can acquire a different solid or face enumeration after an
// importer change. Bind both the assembly and the resolved, bounded local solid.
inline QString layout(const meshflow::GeometryModel& model) {
  QCryptographicHash hash(QCryptographicHash::Sha256);
  auto add=[&](const QByteArray& part){hash.addData(part); hash.addData(QByteArrayLiteral("|"));};
  add("cad-v1"); add(QByteArray::fromStdString(model.unit_name));
  add(QByteArray::number(model.length_unit,'g',15)); add(QByteArray::number(model.promoted_shells));
  add(QByteArray::number(model.selected_solid));
  for (int id:model.bounded_faces) add(QByteArray::number(id));
  for (const auto& solid:model.solids) {
    add("solid"); add(QByteArray::number(solid.id)); add(QByteArray::number(solid.volume,'g',14));
    for (double v:solid.bbox) add(QByteArray::number(v,'g',14));
  }
  for (const auto& face:model.faces) {
    add("face"); add(QByteArray::number(face.id)); add(QByteArray::fromStdString(face.digest));
  }
  return QString::fromLatin1(hash.result().toHex());
}

inline Regions decode(const meshflow::GeometryModel& model, const QString& key, const QJsonObject& config) {
  if (key.size()!=64 || model.selected_solid || model.solids.size()<2) return {};
  const auto entry=config.value(key).toObject();
  if (entry["unit"].toString()!=QString::fromStdString(model.unit_name) ||
      entry["layout"].toString()!=layout(model)) return {};
  const auto items=entry["regions"].toObject();
  if (size_t(items.size())!=model.solids.size()) return {};
  Regions result;
  for (const auto& solid:model.solids) {
    const auto item=items[QString::number(solid.id)].toObject();
    Region hint;hint.name=item["name"].toString().left(20);hint.layout=item["layout"].toString();
    const int count=item["faceCount"].toInt();
    if (hint.layout.size()!=64 || count<1 || size_t(count)>model.faces.size() || !item["faces"].isArray()) return {};
    std::set<int> seen;
    for (const auto idValue:item["faces"].toArray()) {
      const int id=idValue.toInt();
      if (id<=0 || id>count || !seen.insert(id).second) return {};
      hint.faces<<QString::number(id);
    }
    result[solid.id]=hint;
  }
  return result;
}
inline Regions read(const meshflow::GeometryModel& model, const QString& key) {
  QFile file(QCoreApplication::applicationDirPath()+"/geometry-hints.json");
  if (!file.open(QIODevice::ReadOnly) || file.size()>1024*1024) return {};
  return decode(model,key,QJsonDocument::fromJson(file.readAll()).object());
}
} // namespace cad_hint
