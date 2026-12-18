// G-code Trim: the main window. SPDX-License-Identifier: MIT
#pragma once

#include <QList>
#include <QMainWindow>
#include <QPointF>
#include <QString>
#include <vector>

#include "session.h"

class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QGraphicsItem;
class QGraphicsPathItem;
class QGraphicsScene;
class QLabel;
class QListWidget;
class QListWidgetItem;
class QRadioButton;
class QTableWidget;
class PreviewView;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(QWidget* parent = nullptr);

    gt::Session& session() { return m_s; }
    // After the session was filled from outside (command line): show it.
    void sessionChanged();
    bool saveScreenshot(const QString& file);

private slots:
    void openProgram();
    void openDxf();
    void saveAs();
    void fit();
    void settingsChanged();
    void layerChanged(QListWidgetItem* item);
    void chainItemChanged(QListWidgetItem* item);
    void shapeEdited();
    void addRect();
    void addCircle();
    void removeShape();
    void previewClicked(QPointF p, double tolerance);
    void warningClicked(QListWidgetItem* item);
    void visibilityChanged();

private:
    void buildUi();
    void fillInputs();        // widgets from the session
    void recompute();
    void redraw();
    void refreshPanels();
    void highlight(const camclip::Path& geom);

    gt::Session m_s;
    bool m_updating = false;
    bool m_fitPending = true;

    PreviewView* m_view = nullptr;
    QGraphicsScene* m_scene = nullptr;
    QGraphicsPathItem* m_highlight = nullptr;
    QList<QGraphicsItem*> m_boundaryItems, m_originalItems, m_chainItems, m_keptItems,
        m_rapidItems, m_pointItems;

    QLabel* m_programInfo = nullptr;
    QLabel* m_dxfInfo = nullptr;
    QComboBox* m_programUnits = nullptr;
    QComboBox* m_dxfUnits = nullptr;
    QListWidget* m_layers = nullptr;
    QListWidget* m_chains = nullptr;
    QCheckBox* m_clipChains = nullptr;
    QTableWidget* m_shapes = nullptr;
    QLabel* m_boundaryInfo = nullptr;

    QRadioButton* m_inside = nullptr;
    QRadioButton* m_outside = nullptr;
    QCheckBox* m_cutZSet = nullptr;
    QDoubleSpinBox* m_cutZ = nullptr;
    QDoubleSpinBox* m_safeZ = nullptr;
    QDoubleSpinBox* m_plunge = nullptr;

    QCheckBox* m_showBoundary = nullptr;
    QCheckBox* m_showOriginal = nullptr;
    QCheckBox* m_showChains = nullptr;
    QCheckBox* m_showKept = nullptr;
    QCheckBox* m_showRapids = nullptr;
    QCheckBox* m_showPoints = nullptr;

    QLabel* m_stats = nullptr;
    QListWidget* m_warnings = nullptr;
    std::vector<camclip::Path> m_warnGeoms;
    QString m_verifyLine;
};
