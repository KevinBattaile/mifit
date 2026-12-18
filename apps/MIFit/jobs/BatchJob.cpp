#include <QDialog>
#include <QDialogButtonBox>
#include <QDir>
#include <QFile>
#include <QMessageBox>
#include <QProcess>
#include <QRegExp>
#include <QSet>
#include <QSettings>
#include <QDateTime>
#include <QFileInfo>
#include <QStatusBar>
#include <QTextBrowser>
#include <QTimer>
#include <QVBoxLayout>
#include <util/utillib.h>
#include "BatchJob.h"
#include "OpenJobResults.h"
#include "ui/uilib.h"
#include <unistd.h>
#ifdef _WIN32
#include <process.h>
#include <time.h>
#endif

BatchJob::BatchJob()
    : workingDirectory_(QDir::current().absolutePath()),
      process(NULL)
{
    setJobId();
    logFile = Application::instance()->jobLogsDirectory().absoluteFilePath(QString("mifit%1.log").arg(jobId()));
}

BatchJob::BatchJob(const QString &dir)
    : workingDirectory_(dir),
      process(NULL)
{
    setJobId();
    logFile = Application::instance()->jobLogsDirectory().absoluteFilePath(QString("mifit%1.log").arg(jobId()));
}

void BatchJob::setWorkingDirectory(const QString &dir)
{
    workingDirectory_ = dir;
    if (workingDirectory_.isEmpty())
    {
        workingDirectory_ = QDir::current().absolutePath();
    }
}

BatchJob::~BatchJob()
{
    if (QFile::exists(logFile))
    {
        QFile::remove(logFile);
    }
}

void BatchJob::setJobId()
{
    jobId_ = getpid()*1000;
    time_t t;
    time(&t);
    jobId_ += abs(static_cast<int>(t)) % 1000;
}

bool BatchJob::StartJob()
{

    process = new QProcess(this);
    process->setProcessChannelMode(QProcess::MergedChannels);
    process->setStandardOutputFile(logFile);
    process->setWorkingDirectory(workingDirectory_);

    QStringList env = QProcess::systemEnvironment();
    env += QString("MIFIT_DIR=") + Application::instance()->GetMolimageHome().c_str();
    env += QString("MIFIT_JOB_ID=") + QString::number(jobId_);
    env += QString("MIFIT_SOCKET_ID=") + MIMainWindow::instance()->scriptPort();
    process->setEnvironment(env);

    connect(process, SIGNAL(finished(int)),
            this, SLOT(doJobFinished()));
    connect(process, SIGNAL(finished(int)),
            this, SLOT(signalJobChanged()));

    process->start(program_, arguments_);
    startTime_ = QDateTime::currentDateTime();
    process->closeWriteChannel();

    bool started = process->waitForStarted();
    if (!started)
    {
        QMessageBox::warning(NULL, "Job Error", QString("Unable to start job %1").arg(jobId_));
        delete process;
        process = NULL;
    }
    jobChanged(this);
    return started;
}

void BatchJob::signalJobChanged()
{
    jobChanged(this);
}

bool BatchJob::isRunning()
{
    return process && (process->state() == QProcess::Running
                       || process->state() == QProcess::Starting);
}

JobFinishedStatusLabel::JobFinishedStatusLabel(const QString &text, int timeout, QStatusBar *parent)
    : QLabel(text, parent),
      statusBar(parent)
{
    statusBar->insertPermanentWidget(0, this, 1);
    QTimer::singleShot(timeout, this, SLOT(remove()));
}

void JobFinishedStatusLabel::remove()
{
    statusBar->removeWidget(this);
}

bool BatchJob::isCanceled()
{
    if (!isSuccess())
        return false;
    QFile f(logFile);
    if (!f.exists())
        return true;
    if (!f.open(QFile::ReadOnly | QFile::Text))
        return false;
    const QString text = QString::fromLocal8Bit(f.readAll()).trimmed();
    return text.isEmpty()
           || text.contains("[Job] Canceled", Qt::CaseInsensitive)
           || text.contains("[Job] Cancelled", Qt::CaseInsensitive);
}

void BatchJob::doJobFinished()
{
    const bool canceled = isCanceled();
    QString message;
    if (canceled)
        message = jobName_.isEmpty() ? QString("[Job] Canceled (job %1)").arg(jobId_)
                                     : QString("[Job] Canceled: %1 (job %2)").arg(jobName_).arg(jobId_);
    else if (!jobName_.isEmpty())
        message = QString("%1 finished (job %2)").arg(jobName_).arg(jobId_);
    else
        message = QString("Job %1 finished").arg(jobId_);

    JobFinishedStatusLabel *messageLabel = new JobFinishedStatusLabel(message, 3000, MIMainWindow::instance()->statusBar());
    messageLabel->setStyleSheet(isSuccess() ? "QLabel { background: springgreen; }" : "QLabel { color: white; font: bold; background: red; }");
    if (canceled)
        messageLabel->setStyleSheet("QLabel { background: lightgray; }");
    Logger::log("%s", message.toLatin1().constData());

    QString rwork, rfree;
    if (!canceled && isSuccess() && finalRValues(rwork, rfree))
        Logger::log("Refinement finished: Final Rwork = %s, Rfree = %s",
                    rwork.toLatin1().constData(), rfree.toLatin1().constData());
    // Only auto-open results this job actually produced: with nothing reported,
    // scanning the working directory would pick up the user's own session/model
    // files and reload them over the open models and maps.
    if (!canceled && isSuccess() && autoOpenResults_
        && QSettings().value("openResultsOnJobFinished", false).toBool())
    {
        const QStringList produced = reportedFiles();
        if (!produced.isEmpty())
            OpenJobResults::autoLoad(workingDirectory_.toStdString(), produced);
        else
            Logger::log("[Job] No new result files reported; nothing opened automatically");
    }
}

void BatchJob::AbortJob()
{
    process->kill();
}

namespace
{
bool lastRPair(const QString &text, const QStringList &patterns, QString &rwork, QString &rfree)
{
    foreach (const QString &pattern, patterns)
    {
        QRegExp rx(pattern, Qt::CaseInsensitive);
        int pos = 0;
        QString w, f;
        while ((pos = rx.indexIn(text, pos)) != -1)
        {
            pos += rx.matchedLength();
            bool okW = false, okF = false;
            const double dw = rx.cap(1).toDouble(&okW);
            const double df = rx.cap(2).toDouble(&okF);
            if (okW && okF && dw > 0.0 && df > 0.0)
            {
                w = rx.cap(1);
                f = rx.cap(2);
            }
        }
        if (!w.isEmpty())
        {
            rwork = w;
            rfree = f;
            return true;
        }
    }
    return false;
}
}

bool BatchJob::finalRValues(QString &rwork, QString &rfree) const
{
    const QString num("([0-9]*\\.?[0-9]+)");
    QStringList patterns;
    patterns << "Final\\s+Rwork\\s*=\\s*" + num + "\\s*,\\s*Rfree\\s*=\\s*" + num
             << "\\bRwork=\\s*" + num + "\\s+Rfree=\\s*" + num;

    QFile f(logFile);
    if (f.open(QFile::ReadOnly | QFile::Text))
    {
        const QString text = QString::fromLocal8Bit(f.readAll());
        if (lastRPair(text, patterns, rwork, rfree))
            return true;
    }

    const QString programLog = programLogFile();
    if (!programLog.isEmpty())
    {
        QFile pf(programLog);
        if (pf.open(QFile::ReadOnly | QFile::Text))
        {
            patterns << "Final\\s+R-work\\s*=\\s*" + num + "\\s*,\\s*R-free\\s*=\\s*" + num;
            if (lastRPair(QString::fromLocal8Bit(pf.readAll()), patterns, rwork, rfree))
                return true;
        }
    }
    return false;
}

QString BatchJob::Info()
{
    QString info = QString("Job name: %1\n"
                   "Job id: %2\n"
                   "Program: %3\n"
                   "Arguments: \"%4\"\n"
                   "Log file: %5\n"
                   "Job directory: %6\n"
                   "Running: %7\n"
                   "Success: %8\n")
           .arg(jobName_.toLatin1().constData())
           .arg(jobId_)
           .arg(program_.toLatin1().constData())
           .arg(arguments_.join("\" \"").toLatin1().constData())
           .arg(logFile.toLatin1().constData())
           .arg(workingDirectory_.toLatin1().constData())
           .arg(isRunning() ? "true" : "false")
           .arg(isSuccess() ? "true" : "false");

    QString rwork, rfree;
    if (!isRunning() && finalRValues(rwork, rfree))
        info += QString("Final Rwork: %1\nFinal Rfree: %2\n").arg(rwork).arg(rfree);
    return info;
}

namespace
{
const char *engineFilePattern = "^(epmr|phaser|molrep)_\\d+\\.(pdb|mtz|log|sum)$";
}

// Paths of existing files mentioned in the captured stdout (as written by
// miexpert/the wrapped program), plus <engine>_<N>.* files found next to them
// or in the job directory. When the start time is known, only files modified
// since the job started (2s grace) are returned, so outputs of earlier runs
// (e.g. an older molrep_6.pdb) are never mixed in. Without a start time
// (historical job), stdout-reported files win and globbing is only a fallback.
QStringList BatchJob::reportedFiles() const
{
    QStringList result;
    QSet<QString> seen;
    QDir workDir(workingDirectory_);
    QStringList dirs;
    dirs << workDir.absolutePath();

    const bool haveStart = startTime_.isValid();
    const QDateTime cutoff = startTime_.addSecs(-2);

    QFile f(logFile);
    if (f.open(QFile::ReadOnly | QFile::Text))
    {
        const QString text = QString::fromLocal8Bit(f.readAll());
        QRegExp rx("([^\\s\"'<>|,;()=]+\\.(?:pdb|mtz|mlw|log|sum))\\b", Qt::CaseInsensitive);
        int pos = 0;
        while ((pos = rx.indexIn(text, pos)) != -1)
        {
            pos += rx.matchedLength();
            QFileInfo fi(workDir.absoluteFilePath(rx.cap(1)));
            if (!fi.isFile())
                continue;
            if (haveStart && fi.lastModified() < cutoff)
                continue;
            const QString path = fi.absoluteFilePath();
            if (seen.contains(path))
                continue;
            seen.insert(path);
            result += path;
            if (!dirs.contains(fi.absolutePath()))
                dirs += fi.absolutePath();
        }
    }

    if (!haveStart && !result.isEmpty())
        return result;

    QRegExp engineRx(engineFilePattern, Qt::CaseInsensitive);
    foreach (const QString &d, dirs)
    {
        QDir dir(d);
        foreach (const QString &name, dir.entryList(QDir::Files | QDir::Readable))
        {
            if (!engineRx.exactMatch(name))
                continue;
            QFileInfo fi(dir.absoluteFilePath(name));
            if (haveStart && fi.lastModified() < cutoff)
                continue;
            const QString path = fi.absoluteFilePath();
            if (!seen.contains(path))
            {
                seen.insert(path);
                result += path;
            }
        }
    }
    return result;
}

// The program's own log (reported in stdout, or <engine>_<N>.log/.sum), newest
// first-choice; empty if none exists.
QString BatchJob::programLogFile() const
{
    QString best;
    QDateTime bestTime;
    foreach (const QString &path, reportedFiles())
    {
        const QString suffix = QFileInfo(path).suffix().toLower();
        if (suffix != "log" && suffix != "sum")
            continue;
        QFileInfo fi(path);
        if (fi.absoluteFilePath() == QFileInfo(logFile).absoluteFilePath())
            continue;
        if (best.isEmpty() || fi.lastModified() > bestTime)
        {
            best = path;
            bestTime = fi.lastModified();
        }
    }
    return best;
}

void BatchJob::ShowLog()
{
    QString shownLog = programLogFile();
    if (shownLog.isEmpty())
        shownLog = logFile;

    QDialog dlg(MIMainWindow::instance());
    dlg.setWindowTitle(shownLog);
    dlg.setModal(true);
    dlg.setSizeGripEnabled(true);
    QVBoxLayout *mainLayout = new QVBoxLayout;
    dlg.setLayout(mainLayout);

    QTextBrowser *browse = new QTextBrowser(&dlg);
    mainLayout->addWidget(browse);

    QDialogButtonBox *bb = new QDialogButtonBox(QDialogButtonBox::Ok, Qt::Horizontal, &dlg);
    mainLayout->addWidget(bb);
    dlg.connect(bb, SIGNAL(accepted()), &dlg, SLOT(accept()));

    QFile logFileObj(shownLog);
    if ( !logFileObj.open(QFile::ReadOnly | QFile::Text) )
    {
        browse->setPlainText(QObject::tr("ERROR: Log file %1 not found!")
                             .arg(shownLog));
    }
    else
    {
        QTextStream logStream(&logFileObj);
        browse->setPlainText(logStream.readAll());
    }

    dlg.exec();
}

QString BatchJob::workingDirectory() const
{
    return workingDirectory_;
}

void BatchJob::openResults()
{
    OpenJobResults::prompt(workingDirectory_.toStdString(), jobName_.toStdString(), reportedFiles());
}

QStringList BatchJob::parseArgs(const QString &program)
{
    QStringList args;
    QString tmp;
    int quoteCount = 0;
    bool inQuote = false;

    // Tokens can be surrounded by double quotes "hello world".
    // Three consecutive double quotes represent
    // the quote character itself.
    for (int i = 0; i < program.size(); ++i)
    {
        if (program.at(i) == QLatin1Char('"'))
        {
            ++quoteCount;
            if (quoteCount == 3)
            {
                // third consecutive quote
                quoteCount = 0;
                tmp += program.at(i);
            }
            continue;
        }
        if (quoteCount)
        {
            if (quoteCount == 1)
                inQuote = !inQuote;
            quoteCount = 0;
        }
        if (!inQuote && program.at(i).isSpace())
        {
            if (!tmp.isEmpty())
            {
                args += tmp;
                tmp.clear();
            }
        }
        else
        {
            tmp += program.at(i);
        }
    }
    if (!tmp.isEmpty())
        args += tmp;

    return args;
}

void BatchJob::setArguments(const QString &arguments)
{
    arguments_ = parseArgs(arguments);
}

void BatchJob::setCommandLine(const QString &command)
{
    arguments_ = parseArgs(command);
    program_ = arguments_.front();
    arguments_.pop_front();
}
