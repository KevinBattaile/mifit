#ifndef mifit_ui_MolProbityProbeRunner_h
#define mifit_ui_MolProbityProbeRunner_h

#include <QObject>
#include <QString>
#include <QByteArray>
#include <QStringList>
#include <QTimer>
#include <QTemporaryDir>
#include <memory>
#include <vector>

class Molecule;
class QProcess;

// Runs `reduce` + `probe` asynchronously on the active model and keeps the parsed
// all-atom contact dots / clash spikes for MIGLWidget to draw.
class MolProbityProbeRunner : public QObject
{
    Q_OBJECT
public:
    enum Kind
    {
        HBond,         // hb
        CloseContact,  // cc
        WideContact,   // wc
        SmallOverlap,  // so
        BadOverlap     // bo
    };

    struct Contact
    {
        Kind kind;
        float gap;
        float x, y, z;       // dot
        float sx, sy, sz;    // spike endpoint (valid when hasSpike)
        bool hasSpike;
    };

    static MolProbityProbeRunner *instance();

    // Resolved once from $PATH (reduce, probe).
    bool toolsAvailable();
    QString reducePath();
    QString probePath();

    bool liveEnabled() const { return live_; }
    void setLiveEnabled(bool on);
    bool clashesOnly() const { return clashesOnly_; }
    void setClashesOnly(bool on);

    static constexpr float kNeighborhoodRadius = 10.0f;
    static constexpr int kDebounceMs = 100;

    // Coalescing entry point: a local run around (cx,cy,cz) after a 100 ms debounce. While
    // reduce/probe is in flight this only records the latest request in m_rerunPending.
    void triggerUpdate(Molecule *model, float cx, float cy, float cz);
    // One-shot clash scan of the whole model (only so/bo are generated); queued if busy.
    void runFullModel(Molecule *model);
    void clear();
    // Kill any in-flight processes (kill + waitForFinished(500)) and drop queued reruns.
    void stopAll();
    bool busy() const { return m_busy; }

    const std::vector<Contact> &contacts() const { return contacts_; }
    const void *resultModel() const { return resultModel_; }

    // Draws dots and spikes in world coordinates with the current ModernShader state.
    void draw(const void *currentModel) const;

    static std::vector<Contact> parseProbeOutput(const QByteArray &out);

signals:
    void contactsChanged();
    void statusMessage(const QString &message);

private slots:
    void startPending();

private:
    explicit MolProbityProbeRunner(QObject *parent = nullptr);

    void startRun(Molecule *model, bool full, float cx, float cy, float cz, bool force);
    void startReduce();
    void startProbe();
    void onReduceFinished(int generation, int exitCode, bool crashed);
    void onProbeFinished(int generation, int exitCode, bool crashed);
    void failRun(const QString &why);
    void finishRun();
    void disposeProcess(QProcess *&proc);
    QByteArray buildPdb(Molecule *model, bool full, float cx, float cy, float cz) const;

    bool resolved_ = false;
    QString reducePath_;
    QString probePath_;

    bool live_ = false;
    bool clashesOnly_ = false;

    QTimer debounce_;
    Molecule *pendingModel_ = nullptr;
    float pendingCenter_[3] = {0, 0, 0};
    Molecule *fullPendingModel_ = nullptr;
    bool m_rerunPending = false;

    bool m_busy = false;
    QProcess *reduce_ = nullptr;
    QProcess *probe_ = nullptr;
    std::unique_ptr<QTemporaryDir> tempDir_;
    int generation_ = 0;
    bool runFull_ = false;
    const void *runModel_ = nullptr;
    QByteArray lastSignature_;
    QByteArray runSignature_;

    std::vector<Contact> contacts_;
    const void *resultModel_ = nullptr;
    bool resultFull_ = false;
};

#endif
