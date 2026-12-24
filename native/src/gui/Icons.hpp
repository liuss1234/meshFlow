#pragma once
#include <QIcon>

enum class Tool { Import, Folder, Recipe, Check, Save, Fit, Cube, Surface, Size, Bounds,
                  Layers, Mesh, Isolate, All, Clear, Flow, Outline, Vtk, Edges, Solid };
QIcon toolIcon(Tool tool);
