#include "Icons.hpp"

#include <QPainter>
#include <QPainterPath>
#include <QPixmap>

#include <array>

QIcon toolIcon(Tool tool) {
  // 图标按工具类型缓存：大模型树有数万面节点，逐项重绘 72×72 图标会冻结界面数秒。
  static std::array<QIcon, static_cast<std::size_t>(Tool::Solid) + 1> cache;
  const std::size_t index = static_cast<std::size_t>(tool);
  if (index < cache.size() && !cache[index].isNull()) {
    return cache[index];
  }
  QPixmap image(72, 72);
  image.fill(Qt::transparent);
  QPainter p(&image);
  p.setRenderHint(QPainter::Antialiasing);
  p.scale(3, 3);
  const QColor ink("#27445b"), gold("#ffbf3e"), blue("#81badb"), light("#e8f4fc");
  p.setPen(QPen(ink, 1.35, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
  auto poly = [&](QColor color, QPolygonF shape) { p.setBrush(color); p.drawPolygon(shape); };
  auto cube = [&] {
    poly(light, {{3,7},{12,2},{21,7},{12,12}});
    poly(blue, {{3,7},{12,12},{12,22},{3,17}});
    poly(gold, {{12,12},{21,7},{21,17},{12,22}});
  };
  switch (tool) {
    case Tool::Import: case Tool::Folder:
      poly(gold, {{2,5},{9,5},{11,7},{20,7},{20,19},{2,19}});
      poly(light, {{2,19},{5,10},{23,10},{20,19}});
      if (tool == Tool::Import) {
        p.setPen(QPen(ink, 1.8)); p.drawLine(15,2,15,14); p.drawPolyline(QPolygonF{{11,10},{15,14},{19,10}});
      }
      break;
    case Tool::Check: case Tool::Recipe: case Tool::Vtk:
      p.setBrush(light); p.drawRect(4,3,14,18); p.drawLine(7,7,15,7); p.drawLine(7,11,12,11);
      if (tool == Tool::Recipe) poly(gold, {{12,11},{22,16},{12,22}});
      else if (tool == Tool::Vtk) poly(blue, {{11,12},{22,11},{18,22}});
      else { p.setPen(QPen(QColor("#16814c"),2.6)); p.drawPolyline(QPolygonF{{10,16},{14,20},{22,10}}); }
      break;
    case Tool::Save:
      poly(blue, {{3,3},{17,3},{21,7},{21,21},{3,21}});
      p.setBrush(Qt::white); p.drawRect(7,3,9,6); p.drawRect(7,13,10,8); p.drawLine(13,5,13,7); break;
    case Tool::Fit: case Tool::Isolate:
      for (int i=0; i<4; ++i) {
        p.drawPolyline(QPolygonF{{3,9},{3,3},{9,3}}); p.translate(24,0); p.rotate(90);
      }
      p.setBrush(tool == Tool::Fit ? blue : gold); p.drawRect(8,8,8,8); break;
    case Tool::Clear:
      poly(light, {{3,3},{17,10},{10,12},{8,20}});
      p.setPen(QPen(QColor("#b54735"),2)); p.drawLine(14,14,21,21); p.drawLine(14,21,21,14); break;
    case Tool::All: {
      QPainterPath eye; eye.moveTo(1,12); eye.quadTo(12,-2,23,12); eye.quadTo(12,26,1,12);
      p.setBrush(light); p.drawPath(eye); p.setBrush(blue); p.drawEllipse(QPoint(12,12),4,4); break;
    }
    case Tool::Size:
      poly(gold, {{2,16},{16,2},{22,8},{8,22}});
      for (int i=0; i<4; ++i) p.drawLine(5+i*3,13-i*3,7+i*3,15-i*3);
      break;
    case Tool::Bounds: case Tool::Surface: case Tool::Layers: case Tool::Edges:
      if (tool == Tool::Layers) for (int y : {7,4})
        poly(blue, {{2,10.0+y},{14,3.0+y},{22,7.0+y},{10,14.0+y}});
      poly(tool == Tool::Bounds ? gold : light, {{2,13},{12,3},{22,10},{12,20}});
      if (tool != Tool::Layers) {
        p.drawLine(2,13,22,10); p.drawLine(12,3,12,20); p.drawLine(7,8,17,15); p.drawLine(7,16,17,6);
      }
      break;
    case Tool::Flow: case Tool::Outline:
      p.drawLine(5,4,5,18); p.drawLine(5,11,11,11); p.drawLine(5,18,11,18);
      p.setBrush(gold); p.drawRect(2,2,10,5); p.setBrush(light); p.drawRect(10,9,11,5); p.drawRect(10,16,11,5); break;
    default:
      cube();
      if (tool == Tool::Mesh) { p.drawLine(3,7,12,22); p.drawLine(12,22,21,7); p.drawLine(12,2,12,12); }
      break;
  }
  p.end();
  QIcon icon(image);
  if (index < cache.size()) {
    cache[index] = icon;
  }
  return icon;
}
