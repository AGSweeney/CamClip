// G-code Trim: the preview. SPDX-License-Identifier: MIT

#include "previewview.h"

#include <QGraphicsScene>
#include <QMouseEvent>
#include <QWheelEvent>
#include <algorithm>
#include <cmath>

PreviewView::PreviewView(QWidget* parent) : QGraphicsView(parent)
{
    setRenderHint(QPainter::Antialiasing, true);
    setDragMode(QGraphicsView::ScrollHandDrag);
    setTransformationAnchor(QGraphicsView::AnchorUnderMouse);
    setResizeAnchor(QGraphicsView::AnchorViewCenter);
    setViewportUpdateMode(QGraphicsView::FullViewportUpdate);
    setBackgroundBrush(QColor(250, 250, 250));
    setTransform(QTransform::fromScale(1.0, -1.0));   // Y up
}

void PreviewView::fit()
{
    if (!scene())
        return;
    QRectF r = scene()->itemsBoundingRect();
    if (r.isEmpty())
        return;
    const double m = 0.04 * std::max(r.width(), r.height());
    r.adjust(-m, -m, m, m);
    fitInView(r, Qt::KeepAspectRatio);
}

void PreviewView::wheelEvent(QWheelEvent* e)
{
    const double f = std::pow(1.0015, static_cast<double>(e->angleDelta().y()));
    scale(f, f);
    e->accept();
}

void PreviewView::mousePressEvent(QMouseEvent* e)
{
    m_press = e->pos();
    QGraphicsView::mousePressEvent(e);
}

void PreviewView::mouseReleaseEvent(QMouseEvent* e)
{
    QGraphicsView::mouseReleaseEvent(e);
    if (e->button() == Qt::LeftButton && (e->pos() - m_press).manhattanLength() < 4) {
        const double s = std::fabs(transform().m11());
        emit clicked(mapToScene(e->pos()), s > 0.0 ? 6.0 / s : 1.0);
    }
}
