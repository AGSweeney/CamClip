// G-code Trim: the preview, Y up, wheel zoom about the cursor, drag to pan.
// SPDX-License-Identifier: MIT
#pragma once

#include <QGraphicsView>
#include <QPoint>
#include <QPointF>

class PreviewView : public QGraphicsView {
    Q_OBJECT
public:
    explicit PreviewView(QWidget* parent = nullptr);
    void fit();

signals:
    // A click without a drag; tolerance is a few pixels in scene units.
    void clicked(QPointF scenePos, double tolerance);

protected:
    void wheelEvent(QWheelEvent* e) override;
    void mousePressEvent(QMouseEvent* e) override;
    void mouseReleaseEvent(QMouseEvent* e) override;

private:
    QPoint m_press;
};
