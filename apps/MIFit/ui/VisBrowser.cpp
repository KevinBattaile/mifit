#include "VisBrowser.h"

#include <QCheckBox>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QHeaderView>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPushButton>
#include <QTableWidget>
#include <QVBoxLayout>

#include "MIGLWidget.h"
#include "core/Molecule.h"
#include <chemlib/chemlib.h>

namespace
{
std::string str(const QJsonValue &v)
{
    if (v.isString())
    {
        return v.toString().toStdString();
    }
    if (v.isDouble())
    {
        return QString::number(v.toDouble()).toStdString();
    }
    if (v.isArray())
    {
        QStringList parts;
        QJsonArray a = v.toArray();
        for (int i = 0; i < a.size(); i++)
        {
            parts << a[i].toVariant().toString();
        }
        return parts.join(" ").toStdString();
    }
    return std::string();
}

std::vector<std::string> strList(const QJsonValue &v)
{
    std::vector<std::string> out;
    if (v.isString())
    {
        out.push_back(v.toString().toStdString());
    }
    else if (v.isArray())
    {
        QJsonArray a = v.toArray();
        for (int i = 0; i < a.size(); i++)
        {
            if (a[i].isString())
            {
                out.push_back(a[i].toString().toStdString());
            }
        }
    }
    return out;
}

std::vector<std::string> splitAtoms(const std::string &s)
{
    std::vector<std::string> out;
    QString cur;
    for (size_t i = 0; i <= s.size(); i++)
    {
        char c = i < s.size() ? s[i] : ' ';
        if (c == ' ' || c == ',' || c == ';' || c == '\t')
        {
            if (!cur.isEmpty())
            {
                out.push_back(cur.toStdString());
                cur.clear();
            }
        }
        else
        {
            cur += c;
        }
    }
    return out;
}
}

std::string VisManifest::resolve(const std::string &p) const
{
    if (p.empty())
    {
        return p;
    }
    QFileInfo fi(QString::fromStdString(p));
    if (fi.isAbsolute())
    {
        return p;
    }
    return QFileInfo(QDir(QString::fromStdString(baseDir)), QString::fromStdString(p)).absoluteFilePath().toStdString();
}

bool VisManifest::load(const std::string &manifestPath, std::string &error)
{
    QFile f(QString::fromStdString(manifestPath));
    if (!f.open(QIODevice::ReadOnly))
    {
        error = "cannot open " + manifestPath;
        return false;
    }
    QJsonParseError pe;
    QJsonDocument doc = QJsonDocument::fromJson(f.readAll(), &pe);
    if (doc.isNull() || !doc.isObject())
    {
        error = "invalid JSON: " + pe.errorString().toStdString();
        return false;
    }
    QJsonObject o = doc.object();
    path = manifestPath;
    baseDir = QFileInfo(QString::fromStdString(manifestPath)).absolutePath().toStdString();
    proteinPdb = resolve(str(o.value("protein_pdb")));
    mode = str(o.value("mode"));
    if (mode != "rhofit")
    {
        mode = "geometry";
    }
    std::vector<std::string> m = strList(o.value("mtz"));
    std::vector<std::string> m2 = strList(o.value("maps"));
    m.insert(m.end(), m2.begin(), m2.end());
    for (size_t i = 0; i < m.size(); i++)
    {
        mtz.push_back(resolve(m[i]));
    }
    std::vector<std::string> d = strList(o.value("dictionaries"));
    for (size_t i = 0; i < d.size(); i++)
    {
        dictionaries.push_back(resolve(d[i]));
    }
    QJsonArray arr = o.value("items").toArray();
    for (int i = 0; i < arr.size(); i++)
    {
        QJsonObject io = arr[i].toObject();
        VisItem it;
        it.chain = str(io.value("chain"));
        it.resseq = io.value("resseq").isString() ? io.value("resseq").toString().toInt() : io.value("resseq").toInt();
        it.resname = str(io.value("resname"));
        it.atoms = str(io.value("atoms"));
        it.type = str(io.value("type"));
        it.description = str(io.value("description"));
        it.severity = io.value("severity").isString() ? io.value("severity").toString().toDouble() : io.value("severity").toDouble();
        it.pdb = resolve(str(io.value("pdb")));
        it.label = str(io.value("label"));
        it.hasScore = io.contains("score") && !io.value("score").isNull();
        it.hasCC = io.contains("cc") && !io.value("cc").isNull();
        it.score = io.value("score").isString() ? io.value("score").toString().toDouble() : io.value("score").toDouble();
        it.cc = io.value("cc").isString() ? io.value("cc").toString().toDouble() : io.value("cc").toDouble();
        items.push_back(it);
    }
    return true;
}

VisBrowser::VisBrowser(MIGLWidget *view, const VisManifest &manifest, Molecule *receptor, QWidget *parent)
    : QWidget(parent), view_(view), manifest_(manifest), receptor_(receptor), solo_(NULL), merge_(NULL)
{
    QVBoxLayout *layout = new QVBoxLayout(this);
    const bool rhofit = manifest_.mode == "rhofit";

    filter_ = new QLineEdit(this);
    filter_->setPlaceholderText(rhofit ? "Filter poses..." : "Filter outliers (residue, type, atoms)...");
    filter_->setClearButtonEnabled(true);
    layout->addWidget(filter_);

    table_ = new QTableWidget(this);
    table_->setSelectionBehavior(QAbstractItemView::SelectRows);
    table_->setSelectionMode(QAbstractItemView::SingleSelection);
    table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    table_->verticalHeader()->hide();
    QStringList headers;
    if (rhofit)
    {
        headers << "Rank/Label" << "Score" << "CC";
    }
    else
    {
        headers << "Residue" << "Type" << "Atoms" << "Deviation/Z";
    }
    table_->setColumnCount(headers.size());
    table_->setHorizontalHeaderLabels(headers);
    table_->setRowCount((int)manifest_.items.size());

    if (rhofit)
    {
        poses_.assign(manifest_.items.size(), (Molecule*)NULL);
    }
    for (size_t i = 0; i < manifest_.items.size(); i++)
    {
        const VisItem &it = manifest_.items[i];
        const int row = (int)i;
        QTableWidgetItem *first = new QTableWidgetItem;
        first->setData(Qt::UserRole, (int)i);
        if (rhofit)
        {
            QString label = QString::fromStdString(it.label.empty() ? QFileInfo(QString::fromStdString(it.pdb)).completeBaseName().toStdString() : it.label);
            first->setText(label);
            first->setToolTip(QString::fromStdString(it.pdb));
            table_->setItem(row, 0, first);
            QTableWidgetItem *s = new QTableWidgetItem;
            QTableWidgetItem *c = new QTableWidgetItem;
            if (it.hasScore)
            {
                s->setData(Qt::DisplayRole, it.score);
            }
            if (it.hasCC)
            {
                c->setData(Qt::DisplayRole, it.cc);
            }
            table_->setItem(row, 1, s);
            table_->setItem(row, 2, c);
        }
        else
        {
            first->setText(QString("%1 %2%3").arg(QString::fromStdString(it.chain), QString::fromStdString(it.resname)).arg(it.resseq));
            first->setToolTip(QString::fromStdString(it.description));
            table_->setItem(row, 0, first);
            table_->setItem(row, 1, new QTableWidgetItem(QString::fromStdString(it.type)));
            QTableWidgetItem *a = new QTableWidgetItem(QString::fromStdString(it.atoms));
            a->setToolTip(QString::fromStdString(it.description));
            table_->setItem(row, 2, a);
            QTableWidgetItem *d = new QTableWidgetItem;
            d->setData(Qt::DisplayRole, it.severity);
            d->setToolTip(QString::fromStdString(it.description));
            table_->setItem(row, 3, d);
        }
    }
    table_->horizontalHeader()->setStretchLastSection(true);
    table_->resizeColumnsToContents();
    table_->setSortingEnabled(true);
    layout->addWidget(table_, 1);

    if (rhofit)
    {
        // Each candidate pose is its own model/layer.
        for (size_t i = 0; i < manifest_.items.size(); i++)
        {
            if (!manifest_.items[i].pdb.empty())
            {
                poses_[i] = view_->loadModelForVis(manifest_.items[i].pdb);
            }
        }
        solo_ = new QCheckBox("Solo Selected Pose", this);
        layout->addWidget(solo_);
        merge_ = new QPushButton("Merge Pose into Receptor", this);
        layout->addWidget(merge_);
        connect(solo_, SIGNAL(toggled(bool)), this, SLOT(soloToggled(bool)));
        connect(merge_, SIGNAL(clicked()), this, SLOT(mergeSelected()));
    }

    status_ = new QLabel(this);
    status_->setWordWrap(true);
    layout->addWidget(status_);

    connect(filter_, SIGNAL(textChanged(QString)), this, SLOT(applyFilter(QString)));
    connect(table_, SIGNAL(itemSelectionChanged()), this, SLOT(rowChanged()));
    if (rhofit)
    {
        table_->sortByColumn(2, Qt::DescendingOrder); // best correlation first
    }
    else
    {
        table_->sortByColumn(3, Qt::DescendingOrder);
    }
    status_->setText(QString("%1 %2").arg((int)manifest_.items.size()).arg(rhofit ? "poses" : "outliers"));
}

int VisBrowser::itemIndexForCurrentRow() const
{
    QList<QTableWidgetItem*> sel = table_->selectedItems();
    if (sel.isEmpty())
    {
        return -1;
    }
    QTableWidgetItem *first = table_->item(sel.first()->row(), 0);
    return first ? first->data(Qt::UserRole).toInt() : -1;
}

void VisBrowser::applyFilter(const QString &text)
{
    for (int r = 0; r < table_->rowCount(); r++)
    {
        bool match = text.isEmpty();
        for (int c = 0; c < table_->columnCount() && !match; c++)
        {
            QTableWidgetItem *it = table_->item(r, c);
            match = it && it->text().contains(text, Qt::CaseInsensitive);
        }
        table_->setRowHidden(r, !match);
    }
}

void VisBrowser::rowChanged()
{
    const int idx = itemIndexForCurrentRow();
    if (idx < 0 || idx >= (int)manifest_.items.size())
    {
        return;
    }
    const VisItem &it = manifest_.items[idx];
    if (manifest_.mode == "rhofit")
    {
        Molecule *pose = poses_[idx];
        if (!pose)
        {
            status_->setText("Pose could not be loaded: " + QString::fromStdString(it.pdb));
            return;
        }
        updateSolo();
        status_->setText(QString::fromStdString(it.label.empty() ? it.pdb : it.label));
        // center on the pose ligand
        std::vector<chemlib::MIAtom*> atoms;
        for (chemlib::Residue *r = pose->residuesBegin(); chemlib::Monomer::isValid(r); r = r->next())
        {
            for (int a = 0; a < r->atomCount(); a++)
            {
                atoms.push_back(r->atom(a));
            }
        }
        view_->visCenterOnAtoms(atoms);
        return;
    }
    const bool ok = view_->visSelectItem(receptor_, it.chain, it.resseq, it.resname, splitAtoms(it.atoms));
    status_->setText(ok ? QString::fromStdString(it.description)
                    : QString("Residue %1 %2 not found in the model").arg(QString::fromStdString(it.chain)).arg(it.resseq));
}

void VisBrowser::updateSolo()
{
    if (!solo_)
    {
        return;
    }
    const int sel = itemIndexForCurrentRow();
    for (size_t i = 0; i < poses_.size(); i++)
    {
        if (poses_[i])
        {
            view_->visSetModelVisible(poses_[i], !solo_->isChecked() || (int)i == sel);
        }
    }
}

void VisBrowser::soloToggled(bool)
{
    updateSolo();
}

void VisBrowser::mergeSelected()
{
    const int idx = itemIndexForCurrentRow();
    if (idx < 0 || !poses_[idx] || !receptor_)
    {
        QMessageBox::information(this, "Merge Pose", "Select a loaded pose first.");
        return;
    }
    if (!view_->visMergeResidues(poses_[idx], receptor_))
    {
        QMessageBox::warning(this, "Merge Pose", "Could not merge the pose into the receptor.");
        return;
    }
    status_->setText("Merged pose into " + QString::fromStdString(receptor_->pathname));
    if (QMessageBox::question(this, "Merge Pose", "Pose merged. Save the receptor model now?",
                              QMessageBox::Yes | QMessageBox::No) == QMessageBox::Yes)
    {
        QString path = QString::fromStdString(receptor_->pathname);
        if (!receptor_->SaveCoordinateFile(path.toStdString().c_str()))
        {
            QMessageBox::warning(this, "Save", "Failed to save " + path);
        }
    }
}
