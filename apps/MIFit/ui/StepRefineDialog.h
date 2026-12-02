#ifndef mifit_ui_StepRefineDialog_h
#define mifit_ui_StepRefineDialog_h

#include <QDialog>
#include <QFrame>
#include <QString>
#include <vector>

class QCheckBox;
class QDoubleSpinBox;
class QComboBox;
class QLabel;
class QProgressBar;
class QPushButton;
class QRadioButton;
class QSpinBox;
class EMap;
class Molecule;

struct StepRefineOptions
{
    enum Scope { AllResidues, SingleChain, ResidueRange };

    Scope scope = AllResidues;
    bool includeWaters = false;
    QString chain;
    int startResidue = 0;
    int endResidue = 0;
    EMap *map = NULL;
    bool threeResidueWindow = false;
    bool preHeal = false;
    bool followInViewport = true;
    double delaySec = 2.0;
};

class StepRefineDialog : public QDialog
{
    Q_OBJECT
public:
    // maps: label/map pairs for every map with density; defaultMap is preselected.
    StepRefineDialog(Molecule *model,
                     const std::vector<std::pair<QString, EMap*> > &maps,
                     EMap *defaultMap,
                     QWidget *parent = 0);

    StepRefineOptions options() const;

private slots:
    void scopeChanged();
    void rangeChainChanged();

private:
    Molecule *model_;
    QRadioButton *allRadio;
    QRadioButton *chainRadio;
    QRadioButton *rangeRadio;
    QCheckBox *waterCheck;
    QComboBox *chainCombo;
    QComboBox *rangeChainCombo;
    QSpinBox *startSpin;
    QSpinBox *endSpin;
    QComboBox *mapCombo;
    QComboBox *windowCombo;
    QCheckBox *healCheck;
    QCheckBox *followCheck;
    QDoubleSpinBox *delaySpin;
    std::vector<EMap*> mapPtrs;
};

// Compact non-modal progress strip with Pause/Resume and Abort controls.
class StepRefineProgressBar : public QFrame
{
    Q_OBJECT
public:
    StepRefineProgressBar(QWidget *parent = 0);

    void begin(int total);
    void setStep(int current, const QString &residueLabel);

    bool isPaused() const
    {
        return paused_;
    }
    bool abortRequested() const
    {
        return abort_;
    }

signals:
    void pauseToggled(bool paused);

private slots:
    void togglePause();
    void requestAbort();

private:
    QLabel *residueLabel_;
    QLabel *counterLabel_;
    QProgressBar *bar_;
    QPushButton *pauseButton_;
    QPushButton *abortButton_;
    int total_;
    bool paused_;
    bool abort_;
};

#endif
