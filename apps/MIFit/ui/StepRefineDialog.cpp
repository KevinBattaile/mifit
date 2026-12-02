#include <QtWidgets>
#include <set>
#include <string>

#include <chemlib/chemlib.h>
#include <chemlib/Residue.h>
#include <core/corelib.h>

#include "EMap.h"
#include "StepRefineDialog.h"

using namespace chemlib;

namespace
{
QString chainLabel(const Residue *r)
{
    return QString::fromStdString(r->chain_id_str()).trimmed();
}
}

StepRefineDialog::StepRefineDialog(Molecule *model,
                                   const std::vector<std::pair<QString, EMap*> > &maps,
                                   EMap *defaultMap,
                                   QWidget *parent)
    : QDialog(parent), model_(model)
{
    setWindowTitle(tr("Step Refine"));

    // chains in order of first appearance
    QStringList chains;
    for (ResidueListIterator r = model->residuesBegin(); r != model->residuesEnd(); ++r)
    {
        QString c = chainLabel(&*r);
        if (!chains.contains(c))
        {
            chains << c;
        }
    }

    QVBoxLayout *top = new QVBoxLayout(this);

    QGroupBox *scopeBox = new QGroupBox(tr("Target Scope"));
    QGridLayout *scopeLayout = new QGridLayout(scopeBox);
    allRadio = new QRadioButton(tr("All chains and residues"));
    allRadio->setChecked(true);
    waterCheck = new QCheckBox(tr("Include waters"));
    waterCheck->setChecked(false);
    chainRadio = new QRadioButton(tr("Single chain"));
    chainCombo = new QComboBox;
    rangeRadio = new QRadioButton(tr("Residue range"));
    rangeChainCombo = new QComboBox;
    startSpin = new QSpinBox;
    endSpin = new QSpinBox;
    startSpin->setRange(-9999, 99999);
    endSpin->setRange(-9999, 99999);
    for (int i = 0; i < chains.size(); i++)
    {
        const QString shown = chains[i].isEmpty() ? tr("(blank)") : chains[i];
        chainCombo->addItem(shown, chains[i]);
        rangeChainCombo->addItem(shown, chains[i]);
    }
    scopeLayout->addWidget(allRadio, 0, 0, 1, 2);
    scopeLayout->addWidget(waterCheck, 0, 2, 1, 2);
    scopeLayout->addWidget(chainRadio, 1, 0);
    scopeLayout->addWidget(chainCombo, 1, 1);
    scopeLayout->addWidget(rangeRadio, 2, 0);
    scopeLayout->addWidget(rangeChainCombo, 2, 1);
    scopeLayout->addWidget(new QLabel(tr("Start residue")), 2, 2);
    scopeLayout->addWidget(startSpin, 2, 3);
    scopeLayout->addWidget(new QLabel(tr("End residue")), 3, 2);
    scopeLayout->addWidget(endSpin, 3, 3);
    top->addWidget(scopeBox);

    QGroupBox *settingsBox = new QGroupBox(tr("Refinement Settings"));
    QFormLayout *form = new QFormLayout(settingsBox);
    mapCombo = new QComboBox;
    int defaultIndex = 0;
    for (size_t i = 0; i < maps.size(); i++)
    {
        mapCombo->addItem(maps[i].first);
        mapPtrs.push_back(maps[i].second);
        if (maps[i].second == defaultMap)
        {
            defaultIndex = (int)i;
        }
    }
    mapCombo->setCurrentIndex(defaultIndex);
    windowCombo = new QComboBox;
    windowCombo->addItem(tr("1 residue"));
    windowCombo->addItem(tr("3 residues (sliding window, refines central residue)"));
    healCheck = new QCheckBox(tr("Pre-heal strained geometry"));
    healCheck->setChecked(false);
    healCheck->setToolTip(tr("Run a quick geometry-only heal pass before density refinement on each window"));
    form->addRow(tr("Target map"), mapCombo);
    form->addRow(tr("Window size"), windowCombo);
    form->addRow(healCheck);
    top->addWidget(settingsBox);

    QGroupBox *viewBox = new QGroupBox(tr("Viewport Progression"));
    QVBoxLayout *viewLayout = new QVBoxLayout(viewBox);
    followCheck = new QCheckBox(tr("Follow refinement in viewport"));
    followCheck->setChecked(true);
    followCheck->setToolTip(tr("Unchecked = fast batch mode: no camera centering or per-step redraws; "
                               "the viewport is rebuilt once when the run ends, pauses or aborts"));
    viewLayout->addWidget(followCheck);
    QHBoxLayout *delayLayout = new QHBoxLayout;
    delayLayout->addWidget(new QLabel(tr("Step delay (s):")));
    delaySpin = new QDoubleSpinBox;
    delaySpin->setRange(0.0, 10.0);
    delaySpin->setSingleStep(0.5);
    delaySpin->setDecimals(1);
    delaySpin->setValue(2.0);
    delaySpin->setToolTip(tr("Time each residue is shown: 25% before refinement, 75% after"));
    delayLayout->addWidget(delaySpin);
    delayLayout->addStretch();
    viewLayout->addLayout(delayLayout);
    connect(followCheck, SIGNAL(toggled(bool)), delaySpin, SLOT(setEnabled(bool)));
    top->addWidget(viewBox);

    QDialogButtonBox *buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
    top->addWidget(buttons);
    connect(buttons, SIGNAL(accepted()), this, SLOT(accept()));
    connect(buttons, SIGNAL(rejected()), this, SLOT(reject()));
    buttons->button(QDialogButtonBox::Ok)->setText(tr("Start"));
    buttons->button(QDialogButtonBox::Ok)->setEnabled(!mapPtrs.empty() && !chains.isEmpty());

    connect(allRadio, SIGNAL(toggled(bool)), this, SLOT(scopeChanged()));
    connect(chainRadio, SIGNAL(toggled(bool)), this, SLOT(scopeChanged()));
    connect(rangeRadio, SIGNAL(toggled(bool)), this, SLOT(scopeChanged()));
    connect(rangeChainCombo, SIGNAL(currentIndexChanged(int)), this, SLOT(rangeChainChanged()));
    rangeChainChanged();
    scopeChanged();
}

void StepRefineDialog::scopeChanged()
{
    waterCheck->setEnabled(!rangeRadio->isChecked());
    chainCombo->setEnabled(chainRadio->isChecked());
    rangeChainCombo->setEnabled(rangeRadio->isChecked());
    startSpin->setEnabled(rangeRadio->isChecked());
    endSpin->setEnabled(rangeRadio->isChecked());
}

void StepRefineDialog::rangeChainChanged()
{
    const QString chain = rangeChainCombo->currentData().toString();
    bool any = false;
    int lo = 0, hi = 0;
    for (ResidueListIterator r = model_->residuesBegin(); r != model_->residuesEnd(); ++r)
    {
        if (chainLabel(&*r) != chain)
        {
            continue;
        }
        bool ok = false;
        int n = QString::fromStdString(r->name()).toInt(&ok);
        if (!ok)
        {
            continue;
        }
        if (!any)
        {
            lo = hi = n;
            any = true;
        }
        lo = std::min(lo, n);
        hi = std::max(hi, n);
    }
    startSpin->setValue(lo);
    endSpin->setValue(hi);
}

StepRefineOptions StepRefineDialog::options() const
{
    StepRefineOptions o;
    if (chainRadio->isChecked())
    {
        o.scope = StepRefineOptions::SingleChain;
        o.chain = chainCombo->currentData().toString();
    }
    else if (rangeRadio->isChecked())
    {
        o.scope = StepRefineOptions::ResidueRange;
        o.chain = rangeChainCombo->currentData().toString();
        o.startResidue = startSpin->value();
        o.endResidue = endSpin->value();
    }
    o.includeWaters = waterCheck->isChecked() && !rangeRadio->isChecked();
    int idx = mapCombo->currentIndex();
    o.map = (idx >= 0 && idx < (int)mapPtrs.size()) ? mapPtrs[idx] : NULL;
    o.threeResidueWindow = windowCombo->currentIndex() == 1;
    o.preHeal = healCheck->isChecked();
    o.followInViewport = followCheck->isChecked();
    o.delaySec = o.followInViewport ? delaySpin->value() : 0.0;
    return o;
}

StepRefineProgressBar::StepRefineProgressBar(QWidget *parent)
    : QFrame(parent), total_(0), paused_(false), abort_(false)
{
    setFrameShape(QFrame::StyledPanel);
    QHBoxLayout *layout = new QHBoxLayout(this);
    layout->setContentsMargins(6, 2, 6, 2);
    residueLabel_ = new QLabel;
    residueLabel_->setMinimumWidth(130);
    counterLabel_ = new QLabel;
    bar_ = new QProgressBar;
    bar_->setTextVisible(false);
    bar_->setFixedWidth(160);
    pauseButton_ = new QPushButton(tr("Pause"));
    abortButton_ = new QPushButton(tr("Abort"));
    layout->addWidget(new QLabel(tr("Step Refine:")));
    layout->addWidget(residueLabel_);
    layout->addWidget(counterLabel_);
    layout->addWidget(bar_);
    layout->addWidget(pauseButton_);
    layout->addWidget(abortButton_);
    connect(pauseButton_, SIGNAL(clicked()), this, SLOT(togglePause()));
    connect(abortButton_, SIGNAL(clicked()), this, SLOT(requestAbort()));
}

void StepRefineProgressBar::begin(int total)
{
    total_ = total;
    paused_ = false;
    abort_ = false;
    pauseButton_->setText(tr("Pause"));
    pauseButton_->setEnabled(true);
    abortButton_->setEnabled(true);
    bar_->setRange(0, std::max(total, 1));
    bar_->setValue(0);
    setStep(0, QString());
}

void StepRefineProgressBar::setStep(int current, const QString &residueLabel)
{
    residueLabel_->setText(residueLabel);
    counterLabel_->setText(QString("%1 / %2").arg(current).arg(total_));
    bar_->setValue(current);
}

void StepRefineProgressBar::togglePause()
{
    paused_ = !paused_;
    pauseButton_->setText(paused_ ? tr("Resume") : tr("Pause"));
    emit pauseToggled(paused_);
}

void StepRefineProgressBar::requestAbort()
{
    abort_ = true;
    paused_ = false;
    pauseButton_->setEnabled(false);
    abortButton_->setEnabled(false);
}
