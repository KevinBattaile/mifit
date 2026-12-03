#include "MolProbityProbeRunner.h"

#include <QProcess>
#include <QFile>
#include <QFileInfo>
#include <QCoreApplication>
#include <QStandardPaths>
#include <QOpenGLContext>
#include "Logger.h"

#ifdef __APPLE__
#include <OpenGL/gl.h>
#else
#include <GL/gl.h>
#endif

#include <algorithm>
#include <cmath>
#include <cctype>
#include <cstring>
#include <string>

#include <chemlib/chemlib.h>
#include <chemlib/Residue.h>
#include <chemlib/mol_util.h>
#include <opengl/ModernShader.h>
#include "core/corelib.h"
#include "core/Molecule.h"

using namespace chemlib;
using mi::opengl::ModernShader;
using mi::opengl::ModernVertex;

namespace
{
struct Color
{
    float r, g, b;
};

Color colorFor(MolProbityProbeRunner::Kind kind)
{
    switch (kind)
    {
    case MolProbityProbeRunner::HBond:        return { 0.45f, 0.95f, 0.45f };
    case MolProbityProbeRunner::CloseContact: return { 0.20f, 0.85f, 0.35f };
    case MolProbityProbeRunner::WideContact:  return { 0.35f, 0.65f, 1.00f };
    case MolProbityProbeRunner::SmallOverlap: return { 1.00f, 0.78f, 0.15f };
    case MolProbityProbeRunner::BadOverlap:   return { 1.00f, 0.15f, 0.45f };
    }
    return { 1.0f, 1.0f, 1.0f };
}

bool parseXYZ(const QByteArray &s, float &x, float &y, float &z)
{
    QList<QByteArray> p = s.split(',');
    if (p.size() < 3)
        return false;
    bool a, b, c;
    x = p[0].trimmed().toFloat(&a);
    y = p[1].trimmed().toFloat(&b);
    z = p[2].trimmed().toFloat(&c);
    return a && b && c;
}
}

MolProbityProbeRunner *MolProbityProbeRunner::instance()
{
    static MolProbityProbeRunner *inst = new MolProbityProbeRunner();
    return inst;
}

MolProbityProbeRunner::MolProbityProbeRunner(QObject *parent)
    : QObject(parent)
{
    debounce_.setSingleShot(true);
    debounce_.setInterval(kDebounceMs);
    connect(&debounce_, &QTimer::timeout, this, &MolProbityProbeRunner::startPending);
    if (QCoreApplication::instance())
        connect(QCoreApplication::instance(), &QCoreApplication::aboutToQuit, this, &MolProbityProbeRunner::stopAll);
}

bool MolProbityProbeRunner::toolsAvailable()
{
    if (!resolved_)
    {
        resolved_ = true;
        reducePath_ = QStandardPaths::findExecutable("reduce");
        probePath_ = QStandardPaths::findExecutable("probe");
        if (reducePath_.isEmpty() || probePath_.isEmpty())
        {
            Logger::log("[MolProbity] Could not find %s on PATH; live contacts disabled",
                        reducePath_.isEmpty() ? (probePath_.isEmpty() ? "reduce and probe" : "reduce")
                                              : "probe");
        }
    }
    return !reducePath_.isEmpty() && !probePath_.isEmpty();
}

QString MolProbityProbeRunner::reducePath()
{
    toolsAvailable();
    return reducePath_;
}

QString MolProbityProbeRunner::probePath()
{
    toolsAvailable();
    return probePath_;
}

void MolProbityProbeRunner::setLiveEnabled(bool on)
{
    if (live_ == on)
        return;
    live_ = on;
    if (!on)
    {
        debounce_.stop();
        stopAll();
        clear();
    }
    else
    {
        toolsAvailable();
    }
}

void MolProbityProbeRunner::setClashesOnly(bool on)
{
    if (clashesOnly_ == on)
        return;
    clashesOnly_ = on;
    emit contactsChanged();
}

void MolProbityProbeRunner::triggerUpdate(Molecule *model, float cx, float cy, float cz)
{
    if (!live_ || !model)
        return;
    pendingModel_ = model;
    pendingCenter_[0] = cx;
    pendingCenter_[1] = cy;
    pendingCenter_[2] = cz;
    if (m_busy)
    {
        m_rerunPending = true;
        return;
    }
    debounce_.start();
}

void MolProbityProbeRunner::runFullModel(Molecule *model)
{
    if (!model)
        return;
    if (m_busy)
    {
        fullPendingModel_ = model;
        m_rerunPending = true;
        return;
    }
    debounce_.stop();
    startRun(model, true, 0, 0, 0, true);
}

void MolProbityProbeRunner::startPending()
{
    if (m_busy)
    {
        m_rerunPending = true;
        return;
    }
    if (fullPendingModel_)
    {
        Molecule *m = fullPendingModel_;
        fullPendingModel_ = nullptr;
        startRun(m, true, 0, 0, 0, true);
        return;
    }
    if (!live_ || !pendingModel_)
        return;
    startRun(pendingModel_, false, pendingCenter_[0], pendingCenter_[1], pendingCenter_[2], false);
}

void MolProbityProbeRunner::clear()
{
    lastSignature_.clear();
    resultFull_ = false;
    if (!contacts_.empty() || resultModel_)
    {
        contacts_.clear();
        resultModel_ = nullptr;
        emit contactsChanged();
    }
}

void MolProbityProbeRunner::disposeProcess(QProcess *&proc)
{
    if (!proc)
        return;
    QProcess *p = proc;
    proc = nullptr;
    p->disconnect(this);
    if (p->state() != QProcess::NotRunning)
    {
        p->kill();
        p->waitForFinished(500);
    }
    p->deleteLater();
}

void MolProbityProbeRunner::stopAll()
{
    ++generation_;
    debounce_.stop();
    pendingModel_ = nullptr;
    fullPendingModel_ = nullptr;
    m_rerunPending = false;
    m_busy = false;
    disposeProcess(reduce_);
    disposeProcess(probe_);
    tempDir_.reset();
    runSignature_.clear();
}

QByteArray MolProbityProbeRunner::buildPdb(Molecule *model, bool full, float cx, float cy, float cz) const
{
    const float r2 = kNeighborhoodRadius * kNeighborhoodRadius;
    QByteArray out;
    int n = 0;
    for (ResidueListIterator it = model->residuesBegin(); it != model->residuesEnd(); ++it)
    {
        Residue *res = &*it;
        if (!full)
        {
            bool near = false;
            for (int i = 0; i < res->atomCount() && !near; i++)
            {
                MIAtom *a = res->atom(i);
                float dx = a->x() - cx, dy = a->y() - cy, dz = a->z() - cz;
                near = dx * dx + dy * dy + dz * dz <= r2;
            }
            if (!near)
                continue;
        }

        std::string full_name = res->name();
        std::string nm = full_name.substr(0, 4);
        if (nm.empty())
            nm = "1";
        else if (nm.size() < 5 && !isalpha((unsigned char)full_name[full_name.size() - 1]))
            nm += ' ';
        char chain = (char)(res->chain_id() & 255);
        const char *rec = (IsPeptide(*res) || IsNucleic(res)) ? "ATOM  " : "HETATM";
        for (int i = 0; i < res->atomCount(); i++)
        {
            MIAtom *a = res->atom(i);
            ++n;
            const char *el = Atomic_Name(a->atomicnumber());
            char alt = a->altloc() ? a->altloc() : ' ';
            const char *fmt;
            if (strlen(a->name()) < 4 && !isdigit((unsigned char)a->name()[0]) && el[0] == ' ')
                fmt = "%6s%5d  %-3s%c%-4s%c%5s%11.3f%8.3f%8.3f%6.2f%6.2f          %2s\n";
            else if (strlen(a->name()) < 5)
                fmt = "%6s%5d %-4s%c%-4s%c%5s%11.3f%8.3f%8.3f%6.2f%6.2f          %2s\n";
            else
                fmt = "%6s%5d%-5s%c%-4s%c%5s%11.3f%8.3f%8.3f%6.2f%6.2f          %2s\n";
            out += QString::asprintf(fmt, rec, n % 100000, a->name(), alt, res->type().c_str(), chain,
                                     nm.c_str(), (double)a->x(), (double)a->y(), (double)a->z(),
                                     (double)a->occ(), (double)a->BValue(), el).toLatin1();
        }
        if (res->linkage_type() & CTERMINUS)
        {
            ++n;
            out += QString::asprintf("TER   %5d      %-4s%c%5s\n", n % 100000, res->type().c_str(), chain, nm.c_str()).toLatin1();
        }
    }
    out += "END\n";
    return out;
}

void MolProbityProbeRunner::startRun(Molecule *model, bool full, float cx, float cy, float cz, bool force)
{
    if (m_busy)
        return;
    if (!MIMoleculeBase::isValid(model))
        return;
    if (!toolsAvailable())
    {
        emit statusMessage(tr("MolProbity: reduce/probe not found on PATH"));
        return;
    }
    QByteArray pdb = buildPdb(model, full, cx, cy, cz);
    if (pdb.size() <= 4)
        return;
    QByteArray sig = (full ? "F" : "L") + pdb;
    if (!force && sig == lastSignature_ && resultModel_ == static_cast<const void *>(model))
        return;

    m_busy = true;
    runSignature_ = sig;
    runFull_ = full;
    runModel_ = model;
    tempDir_.reset(new QTemporaryDir());
    if (!tempDir_->isValid())
    {
        failRun(tr("could not create temporary directory"));
        return;
    }
    QFile in(tempDir_->filePath("input.pdb"));
    if (!in.open(QIODevice::WriteOnly) || in.write(pdb) != pdb.size())
    {
        failRun(tr("could not write input.pdb"));
        return;
    }
    in.close();
    startReduce();
}

void MolProbityProbeRunner::startReduce()
{
    const int gen = generation_;
    QProcess *p = new QProcess(this);
    reduce_ = p;
    p->setWorkingDirectory(tempDir_->path());
    p->setStandardOutputFile(tempDir_->filePath("protonated.pdb"));
    connect(p, &QProcess::finished, this, [this, gen](int code, QProcess::ExitStatus st)
            { onReduceFinished(gen, code, st != QProcess::NormalExit); });
    connect(p, &QProcess::errorOccurred, this, [this, gen](QProcess::ProcessError e)
            {
                if (gen == generation_ && e == QProcess::FailedToStart)
                    failRun(tr("failed to start reduce"));
            });
    p->start(reducePath_, { "-NOFLIP", "-Quiet", "input.pdb" });
}

void MolProbityProbeRunner::onReduceFinished(int generation, int exitCode, bool crashed)
{
    if (generation != generation_ || !reduce_ || !m_busy)
        return;
    const QByteArray err = reduce_->readAllStandardError().trimmed();
    if (exitCode != 0 || crashed)
        Logger::log("[MolProbity] reduce exited with code %d: %s", exitCode, err.constData());
    QFileInfo prot(tempDir_->filePath("protonated.pdb"));
    if (crashed || !prot.exists() || prot.size() == 0)
    {
        failRun(tr("reduce produced no protonated.pdb"));
        return;
    }
    disposeProcess(reduce_);
    startProbe();
}

void MolProbityProbeRunner::startProbe()
{
    const int gen = generation_;
    QProcess *p = new QProcess(this);
    probe_ = p;
    p->setWorkingDirectory(tempDir_->path());
    connect(p, &QProcess::finished, this, [this, gen](int code, QProcess::ExitStatus st)
            { onProbeFinished(gen, code, st != QProcess::NormalExit); });
    connect(p, &QProcess::errorOccurred, this, [this, gen](QProcess::ProcessError e)
            {
                if (gen == generation_ && e == QProcess::FailedToStart)
                    failRun(tr("failed to start probe"));
            });
    QStringList args;
    if (runFull_)
        args << "-u" << "-mc" << "-self" << "-NOVDWOUT" << "-NOHBOND" << "ALL" << "protonated.pdb";
    else
        args << "-u" << "-mc" << "-self" << "ALL" << "protonated.pdb";
    p->start(probePath_, args);
}

void MolProbityProbeRunner::onProbeFinished(int generation, int exitCode, bool crashed)
{
    if (generation != generation_ || !probe_ || !m_busy)
        return;
    const QByteArray out = probe_->readAllStandardOutput();
    const QByteArray err = probe_->readAllStandardError().trimmed();
    if (exitCode != 0 || crashed)
        Logger::log("[MolProbity] probe exited with code %d: %s", exitCode, err.constData());
    std::vector<Contact> parsed = parseProbeOutput(out);
    if (crashed || (exitCode != 0 && parsed.empty()))
    {
        failRun(tr("probe failed"));
        return;
    }
    if (runFull_)
    {
        std::vector<Contact> clashes;
        for (const Contact &c : parsed)
            if (c.kind == SmallOverlap || c.kind == BadOverlap)
                clashes.push_back(c);
        parsed.swap(clashes);
    }
    int clashes = 0;
    for (const Contact &c : parsed)
        clashes += (c.kind == SmallOverlap || c.kind == BadOverlap);
    contacts_.swap(parsed);
    resultModel_ = runModel_;
    resultFull_ = runFull_;
    lastSignature_ = runSignature_;
    emit contactsChanged();
    Logger::log("[MolProbity] Loaded %d contacts (%d clashes)", (int)contacts_.size(), clashes);
    emit statusMessage(tr("MolProbity: %1 contacts (%2 clashes)").arg(contacts_.size()).arg(clashes));
    finishRun();
}

void MolProbityProbeRunner::failRun(const QString &why)
{
    Logger::log("[MolProbity] %s", why.toUtf8().constData());
    emit statusMessage(tr("MolProbity: %1").arg(why));
    finishRun();
}

void MolProbityProbeRunner::finishRun()
{
    // called from a QProcess signal handler, so processes are disposed via deleteLater
    disposeProcess(reduce_);
    disposeProcess(probe_);
    tempDir_.reset();
    runSignature_.clear();
    m_busy = false;
    if (m_rerunPending)
    {
        m_rerunPending = false;
        QTimer::singleShot(0, this, &MolProbityProbeRunner::startPending);
    }
}

std::vector<MolProbityProbeRunner::Contact> MolProbityProbeRunner::parseProbeOutput(const QByteArray &out)
{
    std::vector<Contact> result;
    const QList<QByteArray> lines = out.split('\n');
    for (const QByteArray &line : lines)
    {
        if (line.isEmpty() || line[0] == '@' || line[0] == '#')
            continue;
        const QList<QByteArray> f = line.split(':');
        if (f.size() < 13)
            continue;
        const QByteArray type = f[2].trimmed();
        bool ok = false;
        float gap = f[6].toFloat(&ok);
        if (!ok)
            continue;

        Contact c;
        c.gap = gap;
        c.hasSpike = false;
        c.sx = c.sy = c.sz = 0.0f;
        bool haveDot;
        if (f[7].contains(','))
        {
            // name:pat:type:src:targ:min-gap:gap:spX,spY,spZ:spikeLen:score:stype:ttype:x,y,z:...
            c.hasSpike = parseXYZ(f[7], c.sx, c.sy, c.sz);
            haveDot = parseXYZ(f[12], c.x, c.y, c.z);
        }
        else
        {
            // same record with every coordinate in its own colon-delimited field
            if (f.size() < 17)
                continue;
            bool a, b, d;
            c.sx = f[7].toFloat(&a);
            c.sy = f[8].toFloat(&b);
            c.sz = f[9].toFloat(&d);
            c.hasSpike = a && b && d;
            bool e, g, h;
            c.x = f[14].toFloat(&e);
            c.y = f[15].toFloat(&g);
            c.z = f[16].toFloat(&h);
            haveDot = e && g && h;
        }
        if (!haveDot)
            continue;

        if (type == "hb")
            c.kind = HBond;
        else if (type == "cc")
            c.kind = CloseContact;
        else if (type == "wc")
            c.kind = WideContact;
        else if (type == "so" || type == "bo")
            c.kind = (gap <= -0.4f) ? BadOverlap : SmallOverlap;
        else
            continue;
        result.push_back(c);
    }
    return result;
}

void MolProbityProbeRunner::draw(const void *currentModel) const
{
    if (contacts_.empty() || !currentModel || currentModel != resultModel_)
        return;

    std::vector<ModernVertex> dots, thin, bold;
    for (const Contact &c : contacts_)
    {
        const bool clash = (c.kind == SmallOverlap || c.kind == BadOverlap);
        if (clashesOnly_ && !clash)
            continue;
        const Color col = colorFor(c.kind);
        dots.push_back({ c.x, c.y, c.z, 0, 0, 1, col.r, col.g, col.b, 1.0f, 0, 0 });
        if (clash && c.hasSpike)
        {
            std::vector<ModernVertex> &dst = (c.kind == BadOverlap) ? bold : thin;
            dst.push_back({ c.x, c.y, c.z, 0, 0, 1, col.r, col.g, col.b, 1.0f, 0, 0 });
            dst.push_back({ c.sx, c.sy, c.sz, 0, 0, 1, col.r, col.g, col.b, 1.0f, 0, 0 });
        }
    }
    if (dots.empty())
        return;

    const bool prevLight = ModernShader::isLightingEnabled();
    ModernShader::setLightingEnabled(false);

    // Contact dots are drawn as small screen-aligned crosses through drawLines (triangle quads),
    // so no glPointSize/glLineWidth state is needed and Core Profile limits never apply.
    bool invertible = false;
    const QMatrix4x4 invMV = ModernShader::modelViewMatrix().inverted(&invertible);
    if (invertible)
    {
        const float eps = 0.01f;
        const QVector4D rx = invMV * QVector4D(1, 0, 0, 0);
        const QVector4D ry = invMV * QVector4D(0, 1, 0, 0);
        const QVector3D ax = QVector3D(rx.x(), rx.y(), rx.z()).normalized() * eps;
        const QVector3D ay = QVector3D(ry.x(), ry.y(), ry.z()).normalized() * eps;
        std::vector<ModernVertex> dotLines;
        dotLines.reserve(dots.size() * 4);
        for (const ModernVertex &d : dots)
        {
            ModernVertex v = d;
            for (const QVector3D &a : { ax, ay })
            {
                v.px = d.px - a.x(); v.py = d.py - a.y(); v.pz = d.pz - a.z();
                dotLines.push_back(v);
                v.px = d.px + a.x(); v.py = d.py + a.y(); v.pz = d.pz + a.z();
                dotLines.push_back(v);
            }
        }
        ModernShader::drawLines(dotLines.data(), static_cast<int>(dotLines.size()), 3.0f);
    }
    else
    {
        ModernShader::drawVertices(GL_POINTS, dots.data(), static_cast<int>(dots.size()));
    }
    if (!thin.empty())
        ModernShader::drawLines(thin.data(), static_cast<int>(thin.size()), 2.5f);
    if (!bold.empty())
        ModernShader::drawLines(bold.data(), static_cast<int>(bold.size()), 3.5f);
    ModernShader::setLightingEnabled(prevLight);
}
