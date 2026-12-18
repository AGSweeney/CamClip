// G-code Trim: entry point of the window (and of --cli). SPDX-License-Identifier: MIT

#include <QApplication>
#include <QMessageBox>
#include <QTimer>

#include <cstdio>
#include <string>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#endif

#include "cli.h"
#include "mainwindow.h"

namespace {

// A GUI program has no console; for --cli use the one of the shell it was started from, unless
// the output is already redirected.
void attachConsole()
{
#ifdef _WIN32
    HANDLE h = GetStdHandle(STD_OUTPUT_HANDLE);
    if (h != nullptr && h != INVALID_HANDLE_VALUE && GetFileType(h) != FILE_TYPE_UNKNOWN)
        return;
    if (AttachConsole(ATTACH_PARENT_PROCESS)) {
        std::FILE* f = nullptr;
        freopen_s(&f, "CONOUT$", "w", stdout);
        freopen_s(&f, "CONOUT$", "w", stderr);
    }
#endif
}

} // namespace

int main(int argc, char** argv)
{
    std::vector<std::string> args(argv + 1, argv + argc);
    gt::CmdLine c;
    std::string err;
    const bool parsed = gt::parseCmdLine(args, c, &err);
    if (parsed && (c.cli || c.help)) {
        attachConsole();
        if (c.help) {
            std::printf("%s", gt::usageText());
            return 0;
        }
        return gt::runCli(c);
    }

    QApplication app(argc, argv);
    QApplication::setApplicationName("G-code Trim");
    MainWindow w;
    if (!parsed) {
        QMessageBox::warning(&w, "G-code Trim", QString::fromStdString(err));
    } else if (!c.positional.empty() || !c.shapes.empty()) {
        if (!gt::applyCmdLine(c, w.session(), false, nullptr, &err))
            QMessageBox::warning(&w, "G-code Trim", QString::fromStdString(err));
        w.sessionChanged();
    }
    w.resize(1600, 960);
    w.show();
    if (parsed && !c.screenshot.empty()) {
        const QString file = QString::fromStdString(c.screenshot);
        QTimer::singleShot(600, &w, [&w, file]() {
            w.sessionChanged();
            QTimer::singleShot(400, &w, [&w, file]() {
                const bool ok = w.saveScreenshot(file);
                std::fprintf(ok ? stdout : stderr, "%s %s\n",
                             ok ? "screenshot" : "cannot write", file.toStdString().c_str());
                QApplication::exit(ok ? 0 : 1);
            });
        });
    }
    return app.exec();
}
