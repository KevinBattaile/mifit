#include "OpenJobResults.h"

#include <util/utillib.h>
#include "ui/uilib.h"
#include "ui/MIMainWindow.h"
#include "ui/GenericDataDialog.h"
#include <QFileInfo>
#include <QDateTime>
#include <QDir>
#include <QMessageBox>
#include <QSet>


#include <vector>
#include <algorithm>


namespace
{
// Newest first by modification time only. (Comparing the whole pair compared
// the file names first, so "molrep_6.pdb" always beat "epmr_5.pdb".)
bool later(const QPair<QString, QDateTime> &f1, const QPair<QString, QDateTime> &f2)
{
    if (f1.second != f2.second)
        return f1.second > f2.second;
    return f1.first > f2.first;
}

void sortFileNameByTime(const QDir &dir, QStringList &names)
{
    typedef QPair<QString, QDateTime> FileTime;
    QList<FileTime> fileTimes;
    foreach (const QString &name, names)
    {
        QFileInfo fn(dir.absoluteFilePath(name));
        QDateTime time = fn.lastModified();
        fileTimes += qMakePair(name, time);
    }
    std::sort(fileTimes.begin(), fileTimes.end(), later);

    names.clear();
    foreach (const FileTime &fileTime, fileTimes)
    {
        names += fileTime.first;
    }
}

// Scans the job directory (all *.mlw/*.pdb/*.mtz, which includes
// epmr_N.pdb, phaser_N.pdb, molrep_N.pdb) and merges in files reported by
// the job. Entries from the directory are bare names; reported files outside
// the directory are absolute paths.
void collectFiles(const QDir &dir, const QStringList &extraFiles,
                  QStringList &mlwFiles, QStringList &pdbFiles, QStringList &mtzFiles)
{
    QSet<QString> seen;
    QStringList all;
    foreach (const QString &file, dir.entryList(QDir::Files | QDir::Readable | QDir::NoDotAndDotDot))
    {
        all += file;
        seen.insert(QFileInfo(dir.absoluteFilePath(file)).canonicalFilePath());
    }
    foreach (const QString &extra, extraFiles)
    {
        QFileInfo fi(dir.absoluteFilePath(extra));
        if (!fi.isFile() || !fi.isReadable())
            continue;
        if (seen.contains(fi.canonicalFilePath()))
            continue;
        seen.insert(fi.canonicalFilePath());
        all += fi.absoluteFilePath();
    }

    foreach (const QString &file, all)
    {
        const QString suffix = QFileInfo(file).suffix().toLower();
        if (suffix == "mlw")
            mlwFiles += file;
        else if (suffix == "pdb")
            pdbFiles += file;
        else if (suffix == "mtz")
            mtzFiles += file;
    }

    sortFileNameByTime(dir, mlwFiles);
    sortFileNameByTime(dir, pdbFiles);
    sortFileNameByTime(dir, mtzFiles);
}
}


namespace
{
// Existing, readable .mlw/.pdb/.mtz files explicitly reported by the job
// (absolute paths, de-duplicated), sorted newest first within each type.
void collectReported(const QDir &dir, const QStringList &extraFiles,
                     QStringList &mlwFiles, QStringList &pdbFiles, QStringList &mtzFiles)
{
    QSet<QString> seen;
    foreach (const QString &extra, extraFiles)
    {
        QFileInfo fi(dir.absoluteFilePath(extra));
        if (!fi.isFile() || !fi.isReadable())
            continue;
        if (seen.contains(fi.canonicalFilePath()))
            continue;
        const QString suffix = fi.suffix().toLower();
        if (suffix == "mlw")
            mlwFiles += fi.absoluteFilePath();
        else if (suffix == "pdb")
            pdbFiles += fi.absoluteFilePath();
        else if (suffix == "mtz")
            mtzFiles += fi.absoluteFilePath();
        else
            continue;
        seen.insert(fi.canonicalFilePath());
    }
    sortFileNameByTime(dir, mlwFiles);
    sortFileNameByTime(dir, pdbFiles);
    sortFileNameByTime(dir, mtzFiles);
}
}

bool OpenJobResults::autoLoad(const std::string &workdir, const QStringList &extraFiles)
{
    QDir dir(workdir.c_str());
    if (!dir.exists())
        return false;

    QStringList mlwFiles, pdbFiles, mtzFiles;
    collectReported(dir, extraFiles, mlwFiles, pdbFiles, mtzFiles);
    const bool reported = !(mlwFiles.isEmpty() && pdbFiles.isEmpty() && mtzFiles.isEmpty());

    std::vector<std::string> files;
    bool newWin = true;
    if (reported)
    {
        if (!mlwFiles.isEmpty())
        {
            files.push_back(mlwFiles.first().toStdString());
            newWin = false;
        }
        else
        {
            if (!pdbFiles.isEmpty())
                files.push_back(pdbFiles.first().toStdString());
            if (!mtzFiles.isEmpty())
            {
                // An MTZ much older than the newest PDB is an input, not a result.
                const QDateTime mtzTime = QFileInfo(mtzFiles.first()).lastModified();
                if (pdbFiles.isEmpty()
                    || mtzTime.addSecs(60) >= QFileInfo(pdbFiles.first()).lastModified())
                    files.push_back(mtzFiles.first().toStdString());
            }
        }
        foreach (const std::string &f, files)
            Logger::log("[Job] Opening reported result: %s", f.c_str());
        MIMainWindow::instance()->OpenFiles(files, newWin);
        return true;
    }

    mlwFiles.clear();
    pdbFiles.clear();
    mtzFiles.clear();
    collectFiles(dir, QStringList(), mlwFiles, pdbFiles, mtzFiles);
    if (mlwFiles.isEmpty() && pdbFiles.isEmpty() && mtzFiles.isEmpty())
        return false;

    // Ignore session files older than the job's newest PDB/MTZ.
    QDateTime newest;
    if (!pdbFiles.isEmpty())
        newest = QFileInfo(dir.absoluteFilePath(pdbFiles.first())).lastModified();
    if (!mtzFiles.isEmpty())
    {
        const QDateTime t = QFileInfo(dir.absoluteFilePath(mtzFiles.first())).lastModified();
        if (!newest.isValid() || t > newest)
            newest = t;
    }
    if (newest.isValid())
    {
        QStringList fresh;
        foreach (const QString &m, mlwFiles)
        {
            if (QFileInfo(dir.absoluteFilePath(m)).lastModified() >= newest)
                fresh += m;
        }
        mlwFiles = fresh;
    }

    if (!mlwFiles.isEmpty())
    {
        files.push_back(dir.absoluteFilePath(mlwFiles.first()).toStdString());
        newWin = false;
    }
    if (!pdbFiles.isEmpty())
        files.push_back(dir.absoluteFilePath(pdbFiles.first()).toStdString());
    if (!mtzFiles.isEmpty())
        files.push_back(dir.absoluteFilePath(mtzFiles.first()).toStdString());
    foreach (const std::string &f, files)
        Logger::log("[Job] Opening result: %s", f.c_str());
    MIMainWindow::instance()->OpenFiles(files, newWin);
    return true;
}

void OpenJobResults::prompt(const std::string &workdir, const std::string &jobName, const QStringList &extraFiles)
{
    QDir dir(workdir.c_str());
    if (!dir.exists())
    {
        return;
    }

    QStringList mlwFiles;
    QStringList pdbFiles;
    QStringList mtzFiles;
    collectFiles(dir, extraFiles, mlwFiles, pdbFiles, mtzFiles);

    // Reported job outputs go first, ahead of other files in the directory.
    QStringList repMlw, repPdb, repMtz;
    collectReported(dir, extraFiles, repMlw, repPdb, repMtz);
    const QPair<QStringList *, QStringList *> lists[] = {
        qMakePair(&mlwFiles, &repMlw), qMakePair(&pdbFiles, &repPdb), qMakePair(&mtzFiles, &repMtz)
    };
    for (int i = 0; i < 3; ++i)
    {
        QStringList merged = *lists[i].second;
        QSet<QString> seen;
        foreach (const QString &r, merged)
            seen.insert(QFileInfo(r).canonicalFilePath());
        foreach (const QString &o, *lists[i].first)
        {
            if (!seen.contains(QFileInfo(dir.absoluteFilePath(o)).canonicalFilePath()))
                merged += o;
        }
        *lists[i].first = merged;
    }

    if (!(mlwFiles.size() > 0 || pdbFiles.size() > 0 || mtzFiles.size() > 0))
    {
        std::string s = format("Sorry, unable to open any results because\nno session, PDB, or MTZ files were found in job working directory:\n%s", workdir.c_str());
        QMessageBox::warning(MIMainWindow::instance(), "Open Results unsuccessful", s.c_str());
        return;
    }


    GenericDataDialog dlg;
    dlg.setWindowTitle(QString("Job %1 Finished").arg(jobName.c_str()));

    int fields = 0;
    int mlwField = -1;
    int mtzField = -1;
    int pdbField = -1;
    if (!mlwFiles.empty())
    {
        mlwFiles += "None";
        dlg.addComboField("Load session:", mlwFiles, 0);
        mlwField = fields;
        ++fields;
    }
    if (!mtzFiles.empty())
    {
        mtzFiles += "None";
        dlg.addComboField("Load data:", mtzFiles, 0);
        mtzField = fields;
        ++fields;
    }
    if (!pdbFiles.empty())
    {
        pdbFiles += "None";
        dlg.addComboField("Load PDB:", pdbFiles, 0);
        pdbField = fields;
        ++fields;
    }
    if (dlg.exec() != QDialog::Accepted)
        return;

    std::vector<std::string> files;
    bool newWin = true;
    if (mlwField != -1)
    {
        QString res = mlwFiles.at(dlg.value(mlwField).toInt());
        if (res != "None")
        {
            files.push_back(dir.absoluteFilePath(res).toStdString());
            newWin = false;
        }
    }
    if (pdbField != -1)
    {
        QString res = pdbFiles.at(dlg.value(pdbField).toInt());
        if (res != "None")
        {
            files.push_back(dir.absoluteFilePath(res).toStdString());
        }
    }
    if (mtzField != -1)
    {
        QString res = mtzFiles.at(dlg.value(mtzField).toInt());
        if (res != "None")
        {
            files.push_back(dir.absoluteFilePath(res).toStdString());
        }
    }
    MIMainWindow::instance()->OpenFiles(files, newWin);
}
