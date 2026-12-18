// G-code Trim: the main window. SPDX-License-Identifier: MIT

#include "mainwindow.h"

#include <QAction>
#include <QApplication>
#include <QButtonGroup>
#include <QCheckBox>
#include <QComboBox>
#include <QDockWidget>
#include <QDoubleSpinBox>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QFontDatabase>
#include <QFormLayout>
#include <QGraphicsEllipseItem>
#include <QGraphicsPathItem>
#include <QGraphicsScene>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QMessageBox>
#include <QPainterPath>
#include <QPixmap>
#include <QPushButton>
#include <QRadioButton>
#include <QScrollArea>
#include <QStatusBar>
#include <QTabWidget>
#include <QTableWidget>
#include <QToolBar>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>

#include "previewview.h"
#include "verify.h"

using namespace camclip;

namespace {

const double kPi = 3.14159265358979323846;

QString qs(const std::string& s) { return QString::fromStdString(s); }

void addPath(QPainterPath& qp, const Path& p)
{
    if (p.v.empty())
        return;
    qp.moveTo(p.v.front().p.x, p.v.front().p.y);
    for (std::size_t i = 0; i < p.segmentCount(); ++i) {
        ArcInfo a;
        if (arcOf(p, i, a)) {
            const int n = std::max(2, static_cast<int>(std::ceil(std::fabs(a.sweep) / (kPi / 90.0))));
            for (int k = 1; k <= n; ++k) {
                const double t = a.startAngle + a.sweep * k / n;
                if (k == n)
                    qp.lineTo(a.end.x, a.end.y);
                else
                    qp.lineTo(a.centre.x + a.radius * std::cos(t), a.centre.y + a.radius * std::sin(t));
            }
        } else {
            const Point e = p.end(i);
            qp.lineTo(e.x, e.y);
        }
    }
    if (p.closed)
        qp.closeSubpath();
}

QPen cosmetic(const QColor& c, double width, Qt::PenStyle style = Qt::SolidLine)
{
    QPen pen(c);
    pen.setCosmetic(true);
    pen.setWidthF(width);
    pen.setStyle(style);
    pen.setCapStyle(Qt::RoundCap);
    pen.setJoinStyle(Qt::RoundJoin);
    return pen;
}

QDoubleSpinBox* spin(double lo, double hi, int decimals)
{
    auto* s = new QDoubleSpinBox;
    s->setRange(lo, hi);
    s->setDecimals(decimals);
    s->setKeyboardTracking(false);
    return s;
}

gt::UnitChoice choiceOf(int index)
{
    return index == 1 ? gt::UnitChoice::MM : index == 2 ? gt::UnitChoice::Inch : gt::UnitChoice::Auto;
}

int indexOf(gt::UnitChoice c)
{
    return c == gt::UnitChoice::MM ? 1 : c == gt::UnitChoice::Inch ? 2 : 0;
}

} // namespace

MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent)
{
    setWindowTitle("G-code Trim");
    buildUi();
    fillInputs();
    recompute();
}

void MainWindow::buildUi()
{
    m_scene = new QGraphicsScene(this);
    m_view = new PreviewView;
    m_view->setScene(m_scene);
    setCentralWidget(m_view);
    connect(m_view, &PreviewView::clicked, this, &MainWindow::previewClicked);

    QToolBar* tb = addToolBar("Main");
    tb->setMovable(false);
    tb->addAction("Open G-code...", this, &MainWindow::openProgram);
    tb->addAction("Open boundary DXF...", this, &MainWindow::openDxf);
    tb->addAction("Save trimmed as...", this, &MainWindow::saveAs);
    tb->addSeparator();
    tb->addAction("Fit", this, &MainWindow::fit);

    // ---- Left: inputs ----
    auto* left = new QWidget;
    auto* lv = new QVBoxLayout(left);

    auto* files = new QGroupBox("Files and units");
    auto* ff = new QFormLayout(files);
    m_programInfo = new QLabel("No program");
    m_programInfo->setWordWrap(true);
    m_programUnits = new QComboBox;
    m_programUnits->addItems({"As in the program (G20/G21)", "mm", "inch"});
    m_dxfInfo = new QLabel("No DXF");
    m_dxfInfo->setWordWrap(true);
    m_dxfUnits = new QComboBox;
    m_dxfUnits->addItems({"Auto ($INSUNITS)", "mm", "inch"});
    ff->addRow("Program:", m_programInfo);
    ff->addRow("Program units:", m_programUnits);
    ff->addRow("DXF:", m_dxfInfo);
    ff->addRow("DXF units:", m_dxfUnits);
    lv->addWidget(files);
    connect(m_programUnits, &QComboBox::currentIndexChanged, this, &MainWindow::settingsChanged);
    connect(m_dxfUnits, &QComboBox::currentIndexChanged, this, &MainWindow::settingsChanged);

    auto* bnd = new QGroupBox("Boundary (any mix of sources)");
    auto* bv = new QVBoxLayout(bnd);
    auto* tabs = new QTabWidget;
    m_layers = new QListWidget;
    tabs->addTab(m_layers, "DXF layers");
    auto* chainPage = new QWidget;
    auto* cv = new QVBoxLayout(chainPage);
    cv->setContentsMargins(2, 2, 2, 2);
    m_chains = new QListWidget;
    m_chains->setToolTip("Closed chains of feed moves in the program. Tick one, or click it in "
                         "the preview, to use it as the boundary.");
    m_clipChains = new QCheckBox("Also clip the boundary loop's own moves");
    cv->addWidget(m_chains);
    cv->addWidget(m_clipChains);
    tabs->addTab(chainPage, "Program loops");
    auto* shapePage = new QWidget;
    auto* sv = new QVBoxLayout(shapePage);
    sv->setContentsMargins(2, 2, 2, 2);
    m_shapes = new QTableWidget(0, 5);
    m_shapes->setHorizontalHeaderLabels({"Shape", "X / CX", "Y / CY", "W / R", "H"});
    m_shapes->verticalHeader()->setVisible(false);
    m_shapes->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    auto* sb = new QHBoxLayout;
    auto* addR = new QPushButton("Add rectangle");
    auto* addC = new QPushButton("Add circle");
    auto* rem = new QPushButton("Remove");
    sb->addWidget(addR);
    sb->addWidget(addC);
    sb->addWidget(rem);
    sv->addWidget(m_shapes);
    sv->addLayout(sb);
    tabs->addTab(shapePage, "Shapes");
    bv->addWidget(tabs);
    m_boundaryInfo = new QLabel;
    m_boundaryInfo->setWordWrap(true);
    bv->addWidget(m_boundaryInfo);
    lv->addWidget(bnd, 1);
    connect(m_layers, &QListWidget::itemChanged, this, &MainWindow::layerChanged);
    connect(m_chains, &QListWidget::itemChanged, this, &MainWindow::chainItemChanged);
    connect(m_clipChains, &QCheckBox::toggled, this, &MainWindow::settingsChanged);
    connect(m_shapes, &QTableWidget::itemChanged, this, &MainWindow::shapeEdited);
    connect(addR, &QPushButton::clicked, this, &MainWindow::addRect);
    connect(addC, &QPushButton::clicked, this, &MainWindow::addCircle);
    connect(rem, &QPushButton::clicked, this, &MainWindow::removeShape);

    auto* trim = new QGroupBox("Trim");
    auto* tf = new QFormLayout(trim);
    m_inside = new QRadioButton("Inside: keep cuts in the boundary (trim to part)");
    m_outside = new QRadioButton("Outside: keep cuts out of it (keep-out zones)");
    auto* group = new QButtonGroup(this);
    group->addButton(m_inside);
    group->addButton(m_outside);
    m_inside->setChecked(true);
    tf->addRow(m_inside);
    tf->addRow(m_outside);
    m_cutZSet = new QCheckBox("Clip at Z <=");
    m_cutZSet->setToolTip("Unticked: feed moves below Z 0 are clipped");
    m_cutZ = spin(-100000.0, 100000.0, 4);
    tf->addRow(m_cutZSet, m_cutZ);
    m_safeZ = spin(-100000.0, 100000.0, 4);
    tf->addRow("Safe Z:", m_safeZ);
    m_plunge = spin(0.001, 1000000.0, 3);
    tf->addRow("Plunge feed:", m_plunge);
    lv->addWidget(trim);
    connect(m_inside, &QRadioButton::toggled, this, &MainWindow::settingsChanged);
    connect(m_cutZSet, &QCheckBox::toggled, this, &MainWindow::settingsChanged);
    connect(m_cutZ, &QDoubleSpinBox::valueChanged, this, &MainWindow::settingsChanged);
    connect(m_safeZ, &QDoubleSpinBox::valueChanged, this, &MainWindow::settingsChanged);
    connect(m_plunge, &QDoubleSpinBox::valueChanged, this, &MainWindow::settingsChanged);

    auto* show = new QGroupBox("Show");
    auto* sg = new QGridLayout(show);
    m_showBoundary = new QCheckBox("Boundary");
    m_showOriginal = new QCheckBox("Original");
    m_showChains = new QCheckBox("Program loops");
    m_showKept = new QCheckBox("Kept cuts");
    m_showRapids = new QCheckBox("New rapids");
    m_showPoints = new QCheckBox("Retract/plunge");
    QCheckBox* boxes[] = {m_showBoundary, m_showOriginal, m_showChains,
                          m_showKept, m_showRapids, m_showPoints};
    int k = 0;
    for (QCheckBox* b : boxes) {
        b->setChecked(true);
        sg->addWidget(b, k / 3, k % 3);
        ++k;
        connect(b, &QCheckBox::toggled, this, &MainWindow::visibilityChanged);
    }
    lv->addWidget(show);

    auto* scroll = new QScrollArea;
    scroll->setWidget(left);
    scroll->setWidgetResizable(true);
    auto* dockL = new QDockWidget("Setup");
    dockL->setFeatures(QDockWidget::NoDockWidgetFeatures);
    dockL->setWidget(scroll);
    dockL->setMinimumWidth(400);
    addDockWidget(Qt::LeftDockWidgetArea, dockL);

    // ---- Right: results ----
    auto* right = new QWidget;
    auto* rv = new QVBoxLayout(right);
    m_stats = new QLabel;
    m_stats->setFont(QFontDatabase::systemFont(QFontDatabase::FixedFont));
    m_stats->setTextInteractionFlags(Qt::TextSelectableByMouse);
    m_stats->setAlignment(Qt::AlignTop | Qt::AlignLeft);
    auto* statsBox = new QGroupBox("Result");
    auto* stl = new QVBoxLayout(statsBox);
    stl->addWidget(m_stats);
    rv->addWidget(statsBox);
    auto* warnBox = new QGroupBox("Warnings (click to show)");
    auto* wl = new QVBoxLayout(warnBox);
    m_warnings = new QListWidget;
    m_warnings->setWordWrap(true);
    wl->addWidget(m_warnings);
    rv->addWidget(warnBox, 1);
    connect(m_warnings, &QListWidget::itemClicked, this, &MainWindow::warningClicked);
    auto* dockR = new QDockWidget("Result");
    dockR->setFeatures(QDockWidget::NoDockWidgetFeatures);
    dockR->setWidget(right);
    dockR->setMinimumWidth(340);
    addDockWidget(Qt::RightDockWidgetArea, dockR);

    statusBar()->showMessage("Wheel: zoom about the cursor. Drag: pan. Click a program loop to "
                             "use it as the boundary.");
}

// ---- Session <-> widgets ----------------------------------------------------------------------

void MainWindow::fillInputs()
{
    m_updating = true;
    const gt::Session& s = m_s;
    const int dec = s.haveProgram ? s.prog.decimals : 4;
    if (s.haveProgram) {
        const gt::Program& p = s.prog;
        m_programInfo->setText(
            QString("%1\n%2 lines, %3%4, %5 decimals")
                .arg(QFileInfo(qs(s.gcodeFile)).fileName())
                .arg(p.blocks.size())
                .arg(p.units == gt::Units::Inch ? "G20 inch" : "G21 mm")
                .arg(p.unitsStated ? "" : " (not stated, assumed)")
                .arg(p.decimals));
    } else {
        m_programInfo->setText("No program");
    }
    m_programUnits->setCurrentIndex(indexOf(s.programUnits));
    m_dxfUnits->setCurrentIndex(indexOf(s.dxfUnits));
    m_dxfInfo->setText(s.haveDxf ? QFileInfo(qs(s.dxfFile)).fileName() : QString("No DXF"));

    m_layers->clear();
    for (const std::string& l : s.dxf.layers) {
        auto* it = new QListWidgetItem(qs(l), m_layers);
        it->setFlags(Qt::ItemIsUserCheckable | Qt::ItemIsEnabled);
        it->setCheckState(s.dxfLayers.count(l) ? Qt::Checked : Qt::Unchecked);
    }
    m_chains->clear();
    for (std::size_t i = 0; i < s.chains.size(); ++i) {
        const gt::Chain& c = s.chains[i];
        auto* it = new QListWidgetItem(
            QString("Lines %1-%2   Z %3   length %4")
                .arg(c.firstLine)
                .arg(c.lastLine)
                .arg(qs(gt::formatNumber(c.z, dec)))
                .arg(qs(gt::formatNumber(c.length, 2))),
            m_chains);
        it->setFlags(Qt::ItemIsUserCheckable | Qt::ItemIsEnabled | Qt::ItemIsSelectable);
        it->setCheckState(s.chainSel.count(static_cast<int>(i)) ? Qt::Checked : Qt::Unchecked);
    }
    m_clipChains->setChecked(s.clipChains);

    m_shapes->setRowCount(0);
    for (const gt::Shape& sh : s.shapes) {
        const int row = m_shapes->rowCount();
        m_shapes->insertRow(row);
        auto* kind = new QTableWidgetItem(sh.kind == gt::Shape::Rect ? "Rect" : "Circle");
        kind->setFlags(Qt::ItemIsEnabled);
        m_shapes->setItem(row, 0, kind);
        const double v[4] = {sh.a, sh.b, sh.c, sh.d};
        for (int c = 0; c < 4; ++c) {
            auto* it = new QTableWidgetItem(
                sh.kind == gt::Shape::Circle && c == 3 ? QString() : qs(gt::formatNumber(v[c], dec)));
            if (sh.kind == gt::Shape::Circle && c == 3)
                it->setFlags(Qt::NoItemFlags);
            m_shapes->setItem(row, c + 1, it);
        }
    }

    m_inside->setChecked(!s.settings.outside);
    m_outside->setChecked(s.settings.outside);
    m_cutZSet->setChecked(s.settings.cutZSet);
    m_cutZ->setDecimals(dec);
    m_safeZ->setDecimals(dec);
    m_cutZ->setValue(s.settings.cutZ);
    m_cutZ->setEnabled(s.settings.cutZSet);
    m_safeZ->setValue(s.settings.safeZ);
    m_plunge->setValue(s.settings.plungeFeed);
    m_updating = false;
}

void MainWindow::sessionChanged()
{
    m_fitPending = true;
    fillInputs();
    recompute();
}

void MainWindow::settingsChanged()
{
    if (m_updating)
        return;
    m_s.programUnits = choiceOf(m_programUnits->currentIndex());
    m_s.dxfUnits = choiceOf(m_dxfUnits->currentIndex());
    m_s.clipChains = m_clipChains->isChecked();
    m_s.settings.outside = m_outside->isChecked();
    m_s.settings.cutZSet = m_cutZSet->isChecked();
    m_cutZ->setEnabled(m_s.settings.cutZSet);
    m_s.settings.cutZ = m_cutZ->value();
    m_s.settings.safeZ = m_safeZ->value();
    m_s.settings.plungeFeed = m_plunge->value();
    recompute();
}

void MainWindow::layerChanged(QListWidgetItem* item)
{
    if (m_updating)
        return;
    const std::string layer = item->text().toStdString();
    if (item->checkState() == Qt::Checked)
        m_s.dxfLayers.insert(layer);
    else
        m_s.dxfLayers.erase(layer);
    recompute();
}

void MainWindow::chainItemChanged(QListWidgetItem* item)
{
    if (m_updating)
        return;
    const int row = m_chains->row(item);
    if (item->checkState() == Qt::Checked)
        m_s.chainSel.insert(row);
    else
        m_s.chainSel.erase(row);
    recompute();
}

void MainWindow::shapeEdited()
{
    if (m_updating)
        return;
    for (int row = 0; row < m_shapes->rowCount() && row < static_cast<int>(m_s.shapes.size()); ++row) {
        gt::Shape& sh = m_s.shapes[static_cast<std::size_t>(row)];
        double* v[4] = {&sh.a, &sh.b, &sh.c, &sh.d};
        for (int c = 0; c < 4; ++c) {
            QTableWidgetItem* it = m_shapes->item(row, c + 1);
            if (!it || (sh.kind == gt::Shape::Circle && c == 3))
                continue;
            bool ok = false;
            const double x = it->text().toDouble(&ok);
            if (ok && std::isfinite(x))
                *v[c] = x;
        }
    }
    recompute();
}

void MainWindow::addRect()
{
    gt::Shape s;
    s.kind = gt::Shape::Rect;
    const Box b = bounds(m_s.haveProgram ? gt::previewOf(m_s.prog).originalFeed : Paths());
    if (!b.empty()) {
        s.a = b.xmin;
        s.b = b.ymin;
        s.c = std::max(1.0, (b.xmax - b.xmin) / 5.0);
        s.d = std::max(1.0, (b.ymax - b.ymin) / 5.0);
    } else {
        s.c = s.d = 10.0;
    }
    m_s.shapes.push_back(s);
    fillInputs();
    recompute();
}

void MainWindow::addCircle()
{
    gt::Shape s;
    s.kind = gt::Shape::Circle;
    const Box b = bounds(m_s.haveProgram ? gt::previewOf(m_s.prog).originalFeed : Paths());
    if (!b.empty()) {
        s.a = (b.xmin + b.xmax) / 2.0;
        s.b = (b.ymin + b.ymax) / 2.0;
        s.c = std::max(1.0, std::min(b.xmax - b.xmin, b.ymax - b.ymin) / 8.0);
    } else {
        s.c = 5.0;
    }
    m_s.shapes.push_back(s);
    fillInputs();
    recompute();
}

void MainWindow::removeShape()
{
    const int row = m_shapes->currentRow();
    if (row < 0 || row >= static_cast<int>(m_s.shapes.size()))
        return;
    m_s.shapes.erase(m_s.shapes.begin() + row);
    fillInputs();
    recompute();
}

// ---- Files ----------------------------------------------------------------------------------

void MainWindow::openProgram()
{
    const QString f = QFileDialog::getOpenFileName(
        this, "Open G-code", QString(),
        "G-code (*.nc *.ngc *.gcode *.tap *.txt);;All files (*)");
    if (f.isEmpty())
        return;
    std::string err;
    if (!m_s.loadProgram(f.toStdString(), &err)) {
        QMessageBox::warning(this, "G-code Trim", qs(err));
        return;
    }
    sessionChanged();
}

void MainWindow::openDxf()
{
    const QString f =
        QFileDialog::getOpenFileName(this, "Open boundary DXF", QString(), "DXF (*.dxf);;All files (*)");
    if (f.isEmpty())
        return;
    std::string err;
    if (!m_s.loadDxfFile(f.toStdString(), &err)) {
        QMessageBox::warning(this, "G-code Trim", qs(err));
        return;
    }
    sessionChanged();
}

void MainWindow::saveAs()
{
    if (!m_s.trimmed) {
        QMessageBox::information(this, "G-code Trim", "Nothing to save: load a program and choose "
                                                      "a boundary first.");
        return;
    }
    const QFileInfo in(qs(m_s.gcodeFile));
    const QString suggestion =
        in.absolutePath() + "/" + in.completeBaseName() + "_trimmed." + in.suffix();
    const QString f = QFileDialog::getSaveFileName(
        this, "Save trimmed G-code", suggestion,
        "G-code (*.nc *.ngc *.gcode *.tap *.txt);;All files (*)");
    if (f.isEmpty())
        return;
    QFile out(f);
    if (!out.open(QIODevice::WriteOnly)) {
        QMessageBox::warning(this, "G-code Trim", "Cannot write " + f);
        return;
    }
    const std::string text = m_s.result.text(m_s.prog.eol);
    out.write(text.data(), static_cast<qint64>(text.size()));
    statusBar()->showMessage("Saved " + f, 8000);
}

void MainWindow::fit() { m_view->fit(); }

// ---- Compute and draw -----------------------------------------------------------------------

void MainWindow::recompute()
{
    QApplication::setOverrideCursor(Qt::WaitCursor);
    m_s.rebuild();
    m_verifyLine.clear();
    if (m_s.trimmed) {
        const gt::VerifyReport v =
            gt::verifyTrim(m_s.prog, m_s.result, m_s.boundary.region, m_s.settings);
        m_verifyLine = v.ok ? QString("Verify: PASS (%1 cut moves on the kept side, worst "
                                      "rounding %2)")
                                  .arg(v.exact + v.withinRounding)
                                  .arg(v.worstWrongSide, 0, 'g', 2)
                            : QString("Verify: FAIL - ") + qs(v.failures.front());
    }
    redraw();
    refreshPanels();
    QApplication::restoreOverrideCursor();
    if (m_fitPending && !m_scene->items().isEmpty()) {
        m_fitPending = false;
        m_view->fit();
    }
}

void MainWindow::redraw()
{
    m_scene->clear();
    m_highlight = nullptr;
    m_boundaryItems.clear();
    m_originalItems.clear();
    m_chainItems.clear();
    m_keptItems.clear();
    m_rapidItems.clear();
    m_pointItems.clear();
    if (!m_s.haveProgram && !m_s.haveDxf && m_s.shapes.empty())
        return;

    auto pathItem = [&](const QPainterPath& qp, const QPen& pen, double z) {
        QGraphicsPathItem* it = m_scene->addPath(qp, pen);
        it->setZValue(z);
        return it;
    };

    const gt::Preview pv = m_s.trimmed ? m_s.result.preview : gt::previewOf(m_s.prog);
    if (m_s.haveProgram) {
        QPainterPath feed, rapid;
        for (const Path& p : pv.originalFeed)
            addPath(feed, p);
        for (const Path& p : pv.originalRapid)
            addPath(rapid, p);
        m_originalItems << pathItem(feed, cosmetic(QColor(120, 140, 170, 90), 1.0), 1)
                        << pathItem(rapid, cosmetic(QColor(150, 150, 150, 90), 1.0, Qt::DotLine), 1);

        QPainterPath chains;
        for (std::size_t i = 0; i < m_s.chains.size(); ++i)
            if (!m_s.chainSel.count(static_cast<int>(i)))
                addPath(chains, m_s.chains[i].path);
        m_chainItems << pathItem(chains, cosmetic(QColor(30, 150, 60, 170), 1.6, Qt::DashDotLine), 2);
    }

    // Boundary: the loops given, outer loops solid, holes dashed.
    QPainterPath outer, holes;
    for (std::size_t i = 0; i < m_s.boundary.loops.size(); ++i) {
        const bool hole = i < m_s.boundary.depth.size() && (m_s.boundary.depth[i] % 2) == 1;
        addPath(hole ? holes : outer, m_s.boundary.loops[i].path);
    }
    const QColor grey = m_s.boundary.ok() ? QColor(90, 90, 90) : QColor(200, 40, 40);
    m_boundaryItems << pathItem(outer, cosmetic(grey, 2.2), 3)
                    << pathItem(holes, cosmetic(grey, 2.2, Qt::DashLine), 3);

    if (m_s.trimmed) {
        QPainterPath lines, arcs, rapids;
        for (const Path& p : pv.keptLines)
            addPath(lines, p);
        for (const Path& p : pv.keptArcs)
            addPath(arcs, p);
        for (const auto& r : pv.newRapids) {
            rapids.moveTo(r.first.x, r.first.y);
            rapids.lineTo(r.second.x, r.second.y);
        }
        m_keptItems << pathItem(lines, cosmetic(QColor(25, 90, 220), 1.8), 4)
                    << pathItem(arcs, cosmetic(QColor(235, 125, 0), 1.8), 4);
        m_rapidItems << pathItem(rapids, cosmetic(QColor(220, 30, 30), 1.2, Qt::DashLine), 5);
        auto dot = [&](Point p, const QColor& c) {
            auto* e = m_scene->addEllipse(-3.0, -3.0, 6.0, 6.0, QPen(Qt::NoPen), QBrush(c));
            e->setFlag(QGraphicsItem::ItemIgnoresTransformations, true);
            e->setPos(p.x, p.y);
            e->setZValue(6);
            m_pointItems << e;
        };
        for (const Point& p : pv.retracts)
            dot(p, QColor(200, 0, 160));
        for (const Point& p : pv.plunges)
            dot(p, QColor(0, 140, 60));
    }

    const QRectF r = m_scene->itemsBoundingRect();
    const double m = std::max(r.width(), r.height()) * 2.0 + 1.0;
    m_scene->setSceneRect(r.adjusted(-m, -m, m, m));
    visibilityChanged();
}

void MainWindow::visibilityChanged()
{
    auto set = [](const QList<QGraphicsItem*>& items, bool on) {
        for (QGraphicsItem* it : items)
            it->setVisible(on);
    };
    set(m_boundaryItems, m_showBoundary->isChecked());
    set(m_originalItems, m_showOriginal->isChecked());
    set(m_chainItems, m_showChains->isChecked());
    set(m_keptItems, m_showKept->isChecked());
    set(m_rapidItems, m_showRapids->isChecked());
    set(m_pointItems, m_showPoints->isChecked());
}

void MainWindow::refreshPanels()
{
    // Boundary summary.
    QString b;
    if (m_s.boundary.loops.empty()) {
        b = "No boundary yet: tick DXF layers, a program loop, or add shapes.";
    } else {
        int holes = 0;
        for (int d : m_s.boundary.depth)
            holes += (d % 2);
        b = QString("%1 loop(s), %2 hole(s)").arg(m_s.boundary.loops.size()).arg(holes);
        if (m_s.haveDxf)
            b += "\nDXF units: " + qs(m_s.dxfUnitsNote) + QString(" (x %1)").arg(m_s.dxfFactor, 0, 'g', 6);
        if (!m_s.boundary.error.empty())
            b += "\nError: " + qs(m_s.boundary.error);
    }
    m_boundaryInfo->setText(b);
    m_boundaryInfo->setStyleSheet(m_s.boundary.error.empty() || m_s.boundary.loops.empty()
                                      ? QString()
                                      : QString("color: #b00000;"));

    // Stats.
    QString st;
    if (m_s.trimmed) {
        st = qs(gt::statsText(m_s)) + "\n" + m_verifyLine;
    } else if (!m_s.result.error.empty()) {
        st = "Error: " + qs(m_s.result.error);
    } else if (!m_s.haveProgram) {
        st = "Open a G-code program.";
    } else {
        st = "Choose a boundary.";
    }
    m_stats->setText(st);

    // Warnings.
    m_warnings->clear();
    m_warnGeoms.clear();
    auto add = [&](int line, const std::string& msg, const Path& geom) {
        auto* it = new QListWidgetItem(
            (line > 0 ? QString("Line %1: ").arg(line) : QString()) + qs(msg), m_warnings);
        it->setData(Qt::UserRole, line);
        it->setData(Qt::UserRole + 1, static_cast<int>(m_warnGeoms.size()));
        m_warnGeoms.push_back(geom);
    };
    if (!m_s.boundary.error.empty() && !m_s.boundary.loops.empty())
        add(0, "Boundary: " + m_s.boundary.error, Path());
    for (const std::string& n : m_s.notes)
        add(0, n, Path());
    if (m_s.haveProgram)
        for (const gt::ParseWarning& w : m_s.prog.warnings)
            add(w.line, w.message, Path());
    for (const gt::TrimWarning& w : m_s.result.warnings)
        add(w.line, w.message, w.geom);
}

void MainWindow::highlight(const Path& geom)
{
    if (m_highlight) {
        m_scene->removeItem(m_highlight);
        delete m_highlight;
        m_highlight = nullptr;
    }
    if (geom.v.empty())
        return;
    QPainterPath qp;
    addPath(qp, geom);
    m_highlight = m_scene->addPath(qp, cosmetic(QColor(255, 200, 0, 220), 7.0));
    m_highlight->setZValue(0.5);
    m_view->centerOn(m_highlight);
}

void MainWindow::warningClicked(QListWidgetItem* item)
{
    const int line = item->data(Qt::UserRole).toInt();
    const int idx = item->data(Qt::UserRole + 1).toInt();
    Path geom;
    if (idx >= 0 && idx < static_cast<int>(m_warnGeoms.size()))
        geom = m_warnGeoms[static_cast<std::size_t>(idx)];
    if (geom.v.empty() && line > 0 && m_s.haveProgram) {
        for (const gt::Block& b : m_s.prog.blocks)
            if (b.line == line) {
                gt::xyMovePath(b, geom);
                if (geom.v.empty() && b.end.knownXY()) {
                    const double r = 0.5;
                    geom = circle(Point{b.end.x, b.end.y}, r);
                }
                break;
            }
    }
    highlight(geom);
    if (line > 0)
        statusBar()->showMessage(QString("Line %1").arg(line), 6000);
}

void MainWindow::previewClicked(QPointF p, double tolerance)
{
    if (!m_s.haveProgram || m_s.chains.empty() || !m_showChains->isChecked())
        return;
    const Point q{p.x(), p.y()};
    int best = -1;
    double bestD = tolerance;
    for (std::size_t i = 0; i < m_s.chains.size(); ++i) {
        const double d = distance(m_s.chains[i].path, q);
        if (d <= bestD) {
            bestD = d;
            best = static_cast<int>(i);
        }
    }
    if (best < 0)
        return;
    if (m_s.chainSel.count(best))
        m_s.chainSel.erase(best);
    else
        m_s.chainSel.insert(best);
    m_updating = true;
    if (QListWidgetItem* it = m_chains->item(best))
        it->setCheckState(m_s.chainSel.count(best) ? Qt::Checked : Qt::Unchecked);
    m_updating = false;
    const gt::Chain& c = m_s.chains[static_cast<std::size_t>(best)];
    statusBar()->showMessage(QString("Program loop lines %1-%2 %3")
                                 .arg(c.firstLine)
                                 .arg(c.lastLine)
                                 .arg(m_s.chainSel.count(best) ? "is now boundary" : "removed"),
                             6000);
    recompute();
}

bool MainWindow::saveScreenshot(const QString& file)
{
    return grab().save(file);
}
