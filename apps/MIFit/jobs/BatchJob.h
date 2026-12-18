#ifndef mifit_jobs_BatchJob_h
#define mifit_jobs_BatchJob_h

#include <string>
#include <QDateTime>
#include <QLabel>
#include <QObject>
#include <QProcess>
#include <QString>
#include <QStringList>

class QStatusBar;

class BatchJob : public QObject
{
    Q_OBJECT

public:

    BatchJob();

    /**
     * @param working_directory - the directory to run the command in - if blank, uses current directory
     */
    BatchJob(const QString &working_directory);

    virtual ~BatchJob();

    void ShowLog();

    /** Existing result/log files mentioned in the job's stdout or named <engine>_<N>.* */
    QStringList reportedFiles() const;

    /** The wrapped program's own log, or empty if none was produced */
    QString programLogFile() const;

    virtual QString Info();

    /**
     * Final Rwork/Rfree reported by a refinement job, parsed from its stdout
     * ("Final Rwork = x, Rfree = y", else "Rwork= x  Rfree= y") or, failing
     * that, the program's own log. Returns false unless both are non-zero numbers.
     */
    bool finalRValues(QString &rwork, QString &rfree) const;

    void setProgram(const QString &program)
    {
        program_ = program;
    }

    void setArguments(const QStringList &arguments)
    {
        arguments_ = arguments;
    }

    void setArguments(const QString &arguments);

    void setCommandLine(const QString &command);

    /**
     * Start the job running
     */
    virtual bool StartJob();

    /**
     * Aborts the job by sending a kill to the operating system
     */
    void AbortJob();

    /**
     * returns true if the job is still running
     */
    bool isRunning();

    /**
     * returns true if the job is a success
     */
    bool isSuccess()
    {
        return process && process->exitStatus() == QProcess::NormalExit && process->exitCode() == 0;
    }

    /**
     * returns true if the job exited cleanly but the user canceled it: the
     * script wrote a cancel marker, or produced no output at all
     */
    bool isCanceled();

    /**
     * A unique job id
     */
    unsigned long jobId() const
    {
        return jobId_;
    }

    QString workingDirectory() const;
    void setWorkingDirectory(const QString &dir);

    QString jobName() const
    {
        return jobName_;
    }

    /** Jobs such as reports produce no models to load; disable auto-open for them */
    void setAutoOpenResults(bool autoOpen)
    {
        autoOpenResults_ = autoOpen;
    }

    void setJobName(const QString &jobName)
    {
        jobName_ = jobName;
    }

    void openResults();

    static QStringList parseArgs(const QString &program);

signals:
    void jobChanged(BatchJob*);

protected:
    void setJobId();

    unsigned long jobId_;
    QString jobName_;
    QString program_;
    QStringList arguments_;
    QString workingDirectory_;
    QString logFile;
    QDateTime startTime_;
    bool autoOpenResults_ = true;
    QProcess *process;

protected slots:
    virtual void doJobFinished();
    void signalJobChanged();

};

class JobFinishedStatusLabel : public QLabel
{
    Q_OBJECT
public:
    JobFinishedStatusLabel(const QString &text, int timeout, QStatusBar *parent = 0);

private:
    QStatusBar *statusBar;

private slots:
    void remove();
};

#endif // ifndef mifit_jobs_BatchJob_h
