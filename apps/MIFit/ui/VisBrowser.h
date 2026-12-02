#ifndef MIFIT_UI_VISBROWSER_H_
#define MIFIT_UI_VISBROWSER_H_

#include <string>
#include <vector>
#include <QWidget>

class QTableWidget;
class QLineEdit;
class QCheckBox;
class QPushButton;
class QLabel;
class MIGLWidget;
class Molecule;

// Contents of a --vis-manifest JSON file.
struct VisItem
{
    // geometry mode
    std::string chain, resname, atoms, type, description;
    int resseq = 0;
    double severity = 0.0;
    // rhofit mode
    std::string pdb, label;
    double score = 0.0, cc = 0.0;
    bool hasScore = false, hasCC = false;
};

struct VisManifest
{
    std::string path, baseDir, proteinPdb, mode;
    std::vector<std::string> mtz, dictionaries;
    std::vector<VisItem> items;

    // Relative paths are resolved against the manifest directory.
    bool load(const std::string &manifestPath, std::string &error);
    std::string resolve(const std::string &p) const;
};

class VisBrowser : public QWidget
{
    Q_OBJECT
public:
    VisBrowser(MIGLWidget *view, const VisManifest &manifest, Molecule *receptor, QWidget *parent = 0);

private slots:
    void applyFilter(const QString &text);
    void rowChanged();
    void soloToggled(bool on);
    void mergeSelected();

private:
    int itemIndexForCurrentRow() const;
    void updateSolo();

    MIGLWidget *view_;
    VisManifest manifest_;
    Molecule *receptor_;
    std::vector<Molecule*> poses_; // parallel to manifest_.items (rhofit mode)
    QTableWidget *table_;
    QLineEdit *filter_;
    QCheckBox *solo_;
    QPushButton *merge_;
    QLabel *status_;
};

#endif
