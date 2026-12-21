#ifndef mifit_legacy_MIMolOPt_h
#define mifit_legacy_MIMolOPt_h

#include <QObject>
#include <set>
#include <vector>
#include <list>
#include <map>

#include <math/mathlib.h>
#include <chemlib/chemlib.h>


class EMapBase;
class Molecule;
class InterpBox;

// called during ligand optimization and full optimization
class MIMolOptCheckPoint
{
public:
    virtual ~MIMolOptCheckPoint()
    {
    }

    virtual bool operator()(chemlib::MIMoleculeBase*) = 0;
};


class MIMolOpt : public QObject
{
    Q_OBJECT
public:
    MIMolOpt();
    virtual ~MIMolOpt();

    bool BuildMainchain(chemlib::Residue *res, chemlib::MIMoleculeBase *model, EMapBase *emap, bool addAtomsToNextResidue = true);
    void RigidOptimize(std::vector<chemlib::MIAtom*>&, chemlib::MIMoleculeBase *fitmol, EMapBase *emap);
    void TorsionOptimize(std::vector<chemlib::MIAtom*> &CurrentAtoms, chemlib::MIMoleculeBase *fitmol, EMapBase *emap,
                         std::vector<chemlib::TORSION> &torsions, bool do_setup = true);
    void FullOptimize(std::vector<chemlib::MIAtom*> &CurrentAtoms, chemlib::MIMoleculeBase *fitmol, EMapBase *emap,
                      const float *center, InterpBox &box, unsigned int refine_level,
                      MIMolOptCheckPoint *checkpoint = 0);
    void LigandOptimize(std::vector<chemlib::MIAtom*> &CurrentAtoms, chemlib::MIMoleculeBase *fitmol, EMapBase *emap,
                        const float *center, InterpBox &box, unsigned int refine_level, chemlib::GeomSaver &conformations,
                        MIMolOptCheckPoint *checkpoint = 0);
    void MolecularReplace(chemlib::MIMoleculeBase *fitmol, EMapBase *emap);
    void RefiAllTorsions(chemlib::Residue *reslist);

    void Purge(chemlib::MIMoleculeBase*);
    void Purge(chemlib::Residue*);
    void Purge(chemlib::MIAtom*);
    void Purge(EMapBase*);

    void Do();
    bool CanUndo()
    {
        return SaveToken > 1 && geomsaver.NumberSets() > 1;
    }

    bool Undo();

    bool Redo();
    bool CanRedo()
    {
        return (int)SaveToken < geomsaver.NumberSets()-1;
    }

    void Reset();
    void Cancel();
    void Accept();
    void Refine();
    // Gradient-based real-space refinement into the current map (see MIMolOpt.cpp).
    // blurRadius > 0 averages the density over a 7-point stencil (wider capture);
    // useMap = false drops the density term (pure geometry heal).
    int RefineRealSpace(int maxIterations = 300, float blurRadius = 0.0F, bool useMap = true, float bumpScale = 1.0F);
    // Pure-geometry heal (untangle with soft bumps, then full-weight polish); no density.
    int RegularizeGeometry();
    // Non-frozen atoms of the current refinement target.
    std::vector<chemlib::MIAtom*> GetRefiningAtoms();
    // Heal geometry, broad density capture (blur 1.2 A), then sharp settle.
    int RefineRealSpaceStaged();

    // Spring-pull one atom of the refinement target towards a point (interactive
    // drag-to-refine).  While set, RefineRealSpace() keeps full geometry weights,
    // switches the map term off and adds E = 0.5*k_pull*|x - x_target|^2.
    void setDragTarget(chemlib::MIAtom *atom, float x, float y, float z)
    {
        if (atom != dragAtom)
        {
            startDragAnchor(atom);
        }
        dragAtom = atom;
        dragTarget[0] = x;
        dragTarget[1] = y;
        dragTarget[2] = z;
    }

    void clearDragTarget()
    {
        dragAtom = NULL;
        dragCA = NULL;
    }

    bool IsDragging()
    {
        return dragAtom != NULL;
    }

    long SetRefiRes(chemlib::Residue *res1, chemlib::Residue *res2, chemlib::MIMoleculeBase *model, EMapBase *emap = NULL);

    void lockRefineTarget();
    void unlockRefineTarget();

    // checks to see is an atom is in those being currently refined
    bool IsBeingRefined(chemlib::MIAtom *atom);
    bool IsRefining()
    {
        return (RefiRes != NULL);
    }

    chemlib::MIMoleculeBase *GetCurrentModel()
    {
        return CurrentModel;
    }

    // not these
    void SetMap(EMapBase *map)
    {
        if (map != CurrentMap)
        {
            mapRms = 0.0F; // re-measured on the next real-space pass
        }
        CurrentMap = map;
    }

    EMapBase *GetMap()
    {
        return CurrentMap;
    }

    int GetBondWeightI()
    {
        return ROUND(10.0F*BondWeight);
    }

    void SetBondWeightI(int v)
    {
        BondWeight = (float)v/10.0F;
    }

    int GetBumpWeightI()
    {
        return ROUND(10.0F*BumpWeight);
    }

    void SetBumpWeightI(int v)
    {
        BumpWeight = (float)v/10.0F;
    }

    int GetPlaneWeightI()
    {
        return ROUND(10.0F*PlaneWeight);
    }

    void SetPlaneWeightI(int v)
    {
        PlaneWeight = (float)v/10.0F;
    }

    int GetAngleWeightI()
    {
        return ROUND(10.0F*AngleWeight);
    }

    void SetAngleWeightI(int v)
    {
        AngleWeight = (float)v/10.0F;
    }

    int GetTorsionWeightI()
    {
        return ROUND(10.0F*TorsionWeight);
    }

    void SetTorsionWeightI(int v)
    {
        TorsionWeight = (float)v/10.0F;
    }

    void SetMapWeightI(int v)
    {
        MapWeight = (float)v/10.0F;
    }

    int GetMapWeightI()
    {
        return ROUND(10.0F*MapWeight);
    }

    int GetNumberCycles()
    {
        return nCycles;
    }

    void SetNumberCycles(int n)
    {
        nCycles = n;
    }

    bool GetRefineWhileFit()
    {
        return fit_while_refine;
    }

    void SetRefineWhileFit(bool v)
    {
        fit_while_refine = v;
    }

    bool GetVerbose()
    {
        return RefiVerbose;
    }

    void SetVerbose(bool v)
    {
        RefiVerbose = v;
    }

    unsigned int SaveToken;

    chemlib::MIMolDictionary dict;

signals:
    void isRefiningChanged(bool);

protected:
    // these belong here
    int FindNeighbours(std::vector<chemlib::MIAtom*> &CurrentAtoms, std::vector<chemlib::MIAtom*> &Neighbours, chemlib::MIMoleculeBase *fitmol, float distance);
    EMapBase *CurrentMap;
    chemlib::MIMoleculeBase *CurrentModel;
    bool RefiVerbose;
    bool fit_while_refine;
    chemlib::GeomSaver geomsaver;
    chemlib::Residue *RefiRes;
    chemlib::Residue *ResActiveModel;
    bool refineTargetLocked;

    float BondWeight, AngleWeight, PlaneWeight, MapWeight, TorsionWeight, BumpWeight;
    int AutoFit;
    int nCycles;
    int nRefiRes;
    int nucleic;

    void internalSetRefiRes(chemlib::Residue *residue, int nResidues);

    int getbonddist(chemlib::Residue *res, chemlib::Bond *bond);

    int minimize_bonds(std::vector<chemlib::Bond>&, unsigned int);
    int minimize_angles(std::vector<chemlib::ANGLE>&, unsigned int);
    int minimize_planes(std::vector<chemlib::PLANE>&, unsigned int);
    int minimize_constraints(std::vector<chemlib::Bond>&, unsigned int nbonds);
    int minimize_bumps(std::vector<chemlib::Bond>&, unsigned int nbumps);
    int minimize_map();
    struct ChiralRestraint
    {
        chemlib::MIAtom *center, *a1, *a2, *a3;
        double target; // target chiral volume (A^3), sign = handedness
    };

    struct OmegaRestraint
    {
        chemlib::MIAtom *a1, *a2, *a3, *a4;
        double target; // radians, 0 (cis) or pi (trans)
    };

    struct PeptideCarbonyl
    {
        chemlib::MIAtom *ca, *c, *o, *n; // CA_i, C_i, O_i, N_(i+1)
    };
    std::vector<PeptideCarbonyl> peptideCarbonyls;

    chemlib::MIAtom *dragAtom;
    chemlib::MIAtom *dragCA = NULL; // CA tethered while a sidechain atom is dragged
    float dragCAStart[3] = {0.0F, 0.0F, 0.0F};
    void startDragAnchor(chemlib::MIAtom *atom);
    float dragTarget[3];
    float kPull;
    float mapRms;
    bool rsRestraintsBuilt;
    double rsStartEGeom = 0.0;
    double rsEndEGeom = 0.0;
    unsigned rsTermMask = 0xFFu; // bit per energy term; used by the gradient self-check
    bool rsGradChecked = false;
    void checkRealSpaceGradient(const std::map<chemlib::MIAtom*, int> &index, const std::vector<chemlib::MIAtom*> &atoms);
    float rsBumpScale = 1.0F;
    int RefineRealSpaceImpl(int maxIterations, float blurRadius, bool useMap);
    std::vector<ChiralRestraint> chiralRestraints;
    std::vector<OmegaRestraint> omegaRestraints;
    void buildRealSpaceRestraints(const std::map<chemlib::MIAtom*, int> &index);
    double realSpaceEnergy(const std::map<chemlib::MIAtom*, int> &index, std::vector<double> *grad,
                           double &egeom, double &emap, float blurRadius = 0.0F, bool useMap = true);
    int minimize_phipsi();
    int minimize_torsions();

    int takestep(int seed);
    float scorestep(chemlib::Bond*, chemlib::ANGLE*, chemlib::PLANE*, chemlib::Bond*, chemlib::Bond*, std::vector<chemlib::MIAtom*>, int count);

    int resetatomderivatives(chemlib::MIAtom * atoms[], int natoms);
    int resetderivatives();
    int applyderivatives();

    void clearRefineTarget();

    float phipsi_energy(float phi, float psi);
    float StdevTorsions();
    float StdevPlanes();
    float StdevAngles();
    float StdevBonds();

public slots:
    void ConnectTo(chemlib::MIMoleculeBase *mol);
    void atomsToBeDeleted(chemlib::MIMoleculeBase *model, const chemlib::MIAtomList &atoms);
    void residuesToBeDeleted(chemlib::MIMoleculeBase *model, std::vector<chemlib::Residue*> &res);
    void moleculeToBeDeleted(chemlib::MIMoleculeBase *molecule);
    void moleculeDeleted(chemlib::MIMoleculeBase *molecule);
};


//@{
// Returns the ideal length of a bond given two atoms.
//@}
float bond_dist(chemlib::MIAtom *atom1, chemlib::MIAtom *atom2);
//@{
// Returns the ideal bond radius given an atom.
//@}
float bond_radius(chemlib::MIAtom *atom);

struct TorsionMatch
{
    bool operator()(const chemlib::TORSION &t, const chemlib::TORSDICT &td) const;
};

void lsqplane(chemlib::PLANE &plane);

#endif // ifndef mifit_legacy_MIMolOPt_h

