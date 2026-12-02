#include <QCoreApplication>
#include <QFileInfo>
#include <QHostAddress>
#include <QTcpSocket>
#include <QTimer>
#include <QXmlStreamReader>

#include <chemlib/chemlib.h>
#include <map/maplib.h>

#include "Displaylist.h"
#include "EMap.h"
#include "MIGLWidget.h"
#include "MIMainWindow.h"
#include "PhenixXmlRpcServer.h"

namespace
{
const int kMaxRequestBytes = 64 * 1024 * 1024;

QVariant parseValue(QXmlStreamReader &xml);

QVariantList parseArray(QXmlStreamReader &xml)
{
    QVariantList list;
    while (!xml.atEnd())
    {
        QXmlStreamReader::TokenType t = xml.readNext();
        if (t == QXmlStreamReader::StartElement && xml.name() == QLatin1String("value"))
        {
            list.append(parseValue(xml));
        }
        else if (t == QXmlStreamReader::EndElement && xml.name() == QLatin1String("array"))
        {
            break;
        }
    }
    return list;
}

QVariantMap parseStruct(QXmlStreamReader &xml)
{
    QVariantMap map;
    QString key;
    while (!xml.atEnd())
    {
        QXmlStreamReader::TokenType t = xml.readNext();
        if (t == QXmlStreamReader::StartElement)
        {
            if (xml.name() == QLatin1String("name"))
            {
                key = xml.readElementText();
            }
            else if (xml.name() == QLatin1String("value"))
            {
                map.insert(key, parseValue(xml));
            }
        }
        else if (t == QXmlStreamReader::EndElement && xml.name() == QLatin1String("struct"))
        {
            break;
        }
    }
    return map;
}

// Called with the reader positioned just after <value>; consumes through </value>.
QVariant parseValue(QXmlStreamReader &xml)
{
    QString text;
    QVariant result;
    bool haveChild = false;
    while (!xml.atEnd())
    {
        QXmlStreamReader::TokenType t = xml.readNext();
        if (t == QXmlStreamReader::Characters)
        {
            text += xml.text().toString();
        }
        else if (t == QXmlStreamReader::StartElement)
        {
            haveChild = true;
            const QStringView name = xml.name();
            if (name == QLatin1String("int") || name == QLatin1String("i4") || name == QLatin1String("i8"))
            {
                result = xml.readElementText().trimmed().toLongLong();
            }
            else if (name == QLatin1String("double"))
            {
                result = xml.readElementText().trimmed().toDouble();
            }
            else if (name == QLatin1String("boolean"))
            {
                const QString b = xml.readElementText().trimmed().toLower();
                result = (b == "1" || b == "true");
            }
            else if (name == QLatin1String("string"))
            {
                result = xml.readElementText();
            }
            else if (name == QLatin1String("array"))
            {
                result = parseArray(xml);
            }
            else if (name == QLatin1String("struct"))
            {
                result = parseStruct(xml);
            }
            else
            {
                result = xml.readElementText();
            }
        }
        else if (t == QXmlStreamReader::EndElement)
        {
            break;
        }
    }
    return haveChild ? result : QVariant(text);
}

QString xmlEscape(const QString &s)
{
    return s.toHtmlEscaped();
}

bool isReflectionFile(const std::string &file)
{
    return EMapBase::IsCCP4MTZFile(file.c_str()) || chemlib::IsCifReflectionFile(file);
}
}

PhenixXmlRpcServer::PhenixXmlRpcServer(MIMainWindow *mainWindow)
    : QTcpServer(mainWindow), mainWindow_(mainWindow)
{
    connect(this, SIGNAL(newConnection()), this, SLOT(onNewConnection()));
}

bool PhenixXmlRpcServer::start(quint16 port)
{
    if (!listen(QHostAddress::LocalHost, port))
    {
        mainWindow_->Log(QString("[Phenix XML-RPC] Could not listen on 127.0.0.1:%1 (%2)")
                         .arg(port).arg(errorString()).toStdString());
        return false;
    }
    mainWindow_->Log(QString("[Phenix XML-RPC] Listening on 127.0.0.1:%1").arg(serverPort()).toStdString());
    return true;
}

void PhenixXmlRpcServer::onNewConnection()
{
    while (hasPendingConnections())
    {
        QTcpSocket *socket = nextPendingConnection();
        buffers_.insert(socket, QByteArray());
        connect(socket, SIGNAL(readyRead()), this, SLOT(onReadyRead()));
        connect(socket, SIGNAL(disconnected()), this, SLOT(onDisconnected()));
    }
}

void PhenixXmlRpcServer::onDisconnected()
{
    QTcpSocket *socket = qobject_cast<QTcpSocket*>(sender());
    if (socket)
    {
        buffers_.remove(socket);
        socket->deleteLater();
    }
}

void PhenixXmlRpcServer::onReadyRead()
{
    QTcpSocket *socket = qobject_cast<QTcpSocket*>(sender());
    if (!socket || !buffers_.contains(socket))
    {
        return;
    }
    buffers_[socket].append(socket->readAll());
    while (buffers_.contains(socket) && processBuffer(socket))
    {
    }
}

// Handles one complete HTTP request from the socket's buffer; false if more data is needed.
bool PhenixXmlRpcServer::processBuffer(QTcpSocket *socket)
{
    QByteArray &buf = buffers_[socket];
    const int headerEnd = buf.indexOf("\r\n\r\n");
    if (headerEnd < 0)
    {
        return false;
    }
    const QList<QByteArray> lines = buf.left(headerEnd).split('\n');
    const QList<QByteArray> requestLine = lines.value(0).trimmed().split(' ');
    const QByteArray httpMethod = requestLine.value(0).toUpper();
    const QByteArray path = requestLine.value(1);

    int contentLength = 0;
    for (int i = 1; i < lines.size(); i++)
    {
        const QByteArray line = lines[i].trimmed();
        if (line.toLower().startsWith("content-length:"))
        {
            contentLength = line.mid(15).trimmed().toInt();
        }
    }
    if (contentLength < 0 || contentLength > kMaxRequestBytes)
    {
        sendHttp(socket, 413, "Payload Too Large", QByteArray());
        socket->disconnectFromHost();
        buffers_.remove(socket);
        return false;
    }
    if (buf.size() < headerEnd + 4 + contentLength)
    {
        return false;
    }
    const QByteArray body = buf.mid(headerEnd + 4, contentLength);
    buf.remove(0, headerEnd + 4 + contentLength);

    if (httpMethod != "POST")
    {
        sendHttp(socket, 405, "Method Not Allowed", QByteArray());
    }
    else if (path != "/RPC2" && path != "/")
    {
        sendHttp(socket, 404, "Not Found", QByteArray());
    }
    else
    {
        sendHttp(socket, 200, "OK", handleRequestBody(body));
    }
    return !buf.isEmpty();
}

void PhenixXmlRpcServer::sendHttp(QTcpSocket *socket, int status, const QByteArray &statusText, const QByteArray &body)
{
    QByteArray out = "HTTP/1.1 " + QByteArray::number(status) + " " + statusText + "\r\n";
    out += "Content-Type: text/xml\r\n";
    out += "Content-Length: " + QByteArray::number(body.size()) + "\r\n";
    out += "Connection: keep-alive\r\n\r\n";
    out += body;
    socket->write(out);
}

PhenixXmlRpcServer::Call PhenixXmlRpcServer::parseMethodCall(const QByteArray &xmlData)
{
    Call call;
    QXmlStreamReader xml(xmlData);
    while (!xml.atEnd())
    {
        QXmlStreamReader::TokenType t = xml.readNext();
        if (t != QXmlStreamReader::StartElement)
        {
            continue;
        }
        if (xml.name() == QLatin1String("methodName"))
        {
            call.method = xml.readElementText().trimmed();
            call.valid = true;
        }
        else if (xml.name() == QLatin1String("value"))
        {
            // only <param><value> elements reach here; array/struct values are consumed by parseValue
            call.params.append(parseValue(xml));
        }
    }
    if (xml.hasError() || !call.valid)
    {
        call.valid = false;
        call.error = xml.hasError() ? xml.errorString() : QString("missing methodName");
    }
    return call;
}

QByteArray PhenixXmlRpcServer::wrapResponse(const QByteArray &valueXml)
{
    return "<?xml version=\"1.0\"?>\n<methodResponse><params><param><value>" + valueXml
           + "</value></param></params></methodResponse>\n";
}

QByteArray PhenixXmlRpcServer::faultResponse(int code, const QString &message)
{
    return "<?xml version=\"1.0\"?>\n<methodResponse><fault><value><struct>"
           "<member><name>faultCode</name><value><int>" + QByteArray::number(code) + "</int></value></member>"
           "<member><name>faultString</name><value><string>" + xmlEscape(message).toUtf8()
           + "</string></value></member></struct></value></fault></methodResponse>\n";
}

QByteArray PhenixXmlRpcServer::handleRequestBody(const QByteArray &body)
{
    Call call = parseMethodCall(body);
    if (!call.valid)
    {
        return faultResponse(-32700, "Malformed XML-RPC request: " + call.error);
    }
    QVariant result = dispatch(call);
    if (result.typeId() == QMetaType::Bool)
    {
        return wrapResponse(result.toBool() ? "<boolean>1</boolean>" : "<boolean>0</boolean>");
    }
    return wrapResponse("<int>" + QByteArray::number(result.toInt()) + "</int>");
}

QVariant PhenixXmlRpcServer::dispatch(const Call &call)
{
    const QString &m = call.method;
    const QVariantList &p = call.params;
    auto str = [&p](int i) { return p.value(i).toString().toStdString(); };

    if (m == "is_alive" || m == "ping")
    {
        return true;
    }

    if (m == "graphics_draw")
    {
        MIGLWidget *view = mainWindow_->currentMIGLWidget();
        if (!view)
        {
            return 0;
        }
        view->ReDrawAll();
        view->doRefresh();
        return 1;
    }

    if (m == "set_rotation_centre" || m == "set_rotation_center")
    {
        MIGLWidget *view = mainWindow_->currentMIGLWidget();
        if (!view || p.size() < 3)
        {
            return 0;
        }
        view->phenixCenterOn((float)p[0].toDouble(), (float)p[1].toDouble(), (float)p[2].toDouble());
        view->doRefresh();
        return 1;
    }

    if (m == "set_zoom")
    {
        MIGLWidget *view = mainWindow_->currentMIGLWidget();
        const double scale = p.value(0).toDouble();
        if (!view || scale <= 0.0)
        {
            return 0;
        }
        view->phenixSetZoom(scale);
        return 1;
    }

    if (m == "read_coordinates" || m == "load_pdb" || m == "read_pdb" || m == "handle_read_draw_molecule"
        || m == "handle_read_draw_molecule_with_recentre")
    {
        const std::string file = QFileInfo(QString::fromStdString(str(0))).absoluteFilePath().toStdString();
        MIGLWidget *view = mainWindow_->ensureMIGLWidget();
        if (!view || str(0).empty() || !QFileInfo::exists(QString::fromStdString(file)))
        {
            return -1;
        }
        return view->phenixLoadCoordinates(file);
    }

    if (m == "replace_molecule_by_model_from_file" || m == "update_model")
    {
        MIGLWidget *view = mainWindow_->ensureMIGLWidget();
        const bool hasImol = (m == "replace_molecule_by_model_from_file");
        const std::string file = QFileInfo(QString::fromStdString(str(hasImol ? 1 : 0))).absoluteFilePath().toStdString();
        if (!view || !QFileInfo::exists(QString::fromStdString(file)))
        {
            return 0;
        }
        int imol = hasImol ? p.value(0).toInt() : view->phenixFindModelByPath(file);
        if (imol < 0 || !view->phenixModelByIndex(imol))
        {
            // update_model for a file that is not open: fall back to the current model, else load it
            Molecule *current = view->GetDisplaylist()->GetCurrentModel();
            imol = (!hasImol && current) ? view->phenixModelIndex(current) : -1;
        }
        if (imol < 0)
        {
            return view->phenixLoadCoordinates(file) >= 0 ? 1 : 0;
        }
        return view->phenixReplaceCoordinates(imol, file) ? 1 : 0;
    }

    if (m == "auto_read_make_and_draw_maps" || m == "load_mtz")
    {
        const std::string file = QFileInfo(QString::fromStdString(str(0))).absoluteFilePath().toStdString();
        MIGLWidget *view = mainWindow_->ensureMIGLWidget();
        if (!view || !QFileInfo::exists(QString::fromStdString(file)) || !isReflectionFile(file))
        {
            return 0;
        }
        view->phenixRemoveMapsFromFile(file);
        return view->loadMtzMapsAuto(file) ? 1 : 0;
    }

    if (m == "make_and_draw_map")
    {
        const std::string file = QFileInfo(QString::fromStdString(str(0))).absoluteFilePath().toStdString();
        MIGLWidget *view = mainWindow_->ensureMIGLWidget();
        if (!view || p.size() < 3 || !QFileInfo::exists(QString::fromStdString(file)))
        {
            return 0;
        }
        const bool useWeight = p.value(4).toInt() != 0;
        const bool isDiff = p.value(5).toInt() != 0;
        auto bare = [](const std::string &s) {
            const size_t pos = s.rfind('/');
            return pos == std::string::npos ? s : s.substr(pos + 1);
        };
        const std::string weight = useWeight ? bare(str(3)) : std::string();
        return view->phenixLoadMapColumns(file, bare(str(1)), bare(str(2)), weight, isDiff) ? 1 : 0;
    }

    QVariant result;
    if (dispatchPhenix(m, p, result))
    {
        return result;
    }

    mainWindow_->Debug("[Phenix XML-RPC] Ignoring unsupported method: " + m.toStdString());
    return 0;
}

namespace
{
bool existingFile(const QString &s)
{
    return !s.isEmpty() && QFileInfo(s).isFile();
}
}

// Methods that Phenix 2.2's wxGUI2/Coot.py (coot_phenix_interface) exposes over XML-RPC.
bool PhenixXmlRpcServer::dispatchPhenix(const QString &m, const QVariantList &p, QVariant &result)
{
    auto call = [this](const QString &method, const QVariantList &params) {
        Call c;
        c.method = method;
        c.params = params;
        c.valid = true;
        return dispatch(c).toInt();
    };
    auto arg = [&p](int i) { return p.value(i).toString(); };
    auto flag = [&p](int i) { return p.value(i).toInt() != 0; };
    // loads the 2Fo-Fc / Fo-Fc column pair f/phi + delf/phi for delf from an MTZ
    auto autoMaps = [this, &call](const QString &file, const QString &f, const QString &delf, const QString &phi) {
        if (!existingFile(file))
        {
            return 0;
        }
        int ok = call("make_and_draw_map", QVariantList() << file << f << (phi + f) << QString() << 0 << 0);
        if (!delf.isEmpty())
        {
            ok = call("make_and_draw_map", QVariantList() << file << delf << (phi + delf) << QString() << 0 << 1) && ok;
        }
        return ok ? 1 : call("auto_read_make_and_draw_maps", QVariantList() << file);
    };
    auto anyMap = [&call](const QString &file, const QString &f, const QString &phi, const QString &fom, bool diff) {
        return call("make_and_draw_map", QVariantList() << file << f << phi << fom << (fom.isEmpty() ? 0 : 1) << (diff ? 1 : 0));
    };
    auto refineMaps = [&](const QString &file, const QString &f, const QString &delf) {
        return autoMaps(file, f, delf, "PH");
    };
    // phenix.refine outputs: <dir>/<base>.mtz (new) or <dir>/<base>_map_coeffs.mtz (old)
    auto refineMtz = [](const QString &dir, const QString &base) {
        const QString a = dir + "/" + base + ".mtz";
        return QFileInfo(a).isFile() ? a : dir + "/" + base + "_map_coeffs.mtz";
    };

    result = 1;

    // --- connection / session management; nothing to do in MIFit
    if (m == "clear" || m == "clear_refinement" || m == "close_tmp_model" || m == "set_client_id"
        || m == "update_settings" || m == "set_projects" || m == "set_current_project" || m == "set_tmp_dir"
        || m == "update_color_setting" || m == "highlight_model_selection" || m == "start_sculptor_gui"
        || m == "clear_compared_models" || m == "set_active_map_for_comparison"
        || m == "set_compared_model_visibility" || m == "run_command" || m == "load_molprobity_gui"
        || m == "load_probe_results" || m == "show_probe_dots" || m == "recalculate_probe_dots")
    {
        return true;
    }
    if (m == "save_compared_models")
    {
        result = 0;
        return true;
    }
    if (m == "quit")
    {
        QTimer::singleShot(0, mainWindow_, SLOT(close()));
        return true;
    }

    // --- models
    if (m == "read_pdb_no_recenter" || m == "read_pdb_recenter" || m == "read_pdb_as_trace"
        || m == "load_alt_orig_ref_model" || m == "show_start_model" || m == "load_phenix_refine_final_pdb")
    {
        QString file = arg(0);
        if (m == "load_phenix_refine_final_pdb")
        {
            file = arg(0) + "/" + arg(1) + ".pdb";
        }
        result = call("read_coordinates", QVariantList() << file);
        if (m == "load_phenix_refine_final_pdb")
        {
            result = result.toInt() >= 0 ? 1 : -1;
        }
        return true;
    }
    if (m == "load_ensemble_refinement")
    {
        const QString base = arg(0);
        const int imol = call("read_coordinates", QVariantList() << (base + ".pdb"));
        result = (imol >= 0 && autoMaps(base + ".mtz", "2FOFCWT", "FOFCWT", "PH")) ? 1 : 0;
        return true;
    }
    if (m == "close_maps" || m == "close_all")
    {
        MIGLWidget *view = mainWindow_->currentMIGLWidget();
        if (view && (m == "close_maps" || flag(0)))
        {
            view->phenixRemoveMapsFromFile(std::string());
            view->doRefresh();
        }
        return true;
    }
    if (m == "close_existing_map")
    {
        MIGLWidget *view = mainWindow_->currentMIGLWidget();
        if (view)
        {
            view->phenixRemoveMapsFromFile(QFileInfo(arg(0)).absoluteFilePath().toStdString());
        }
        return true;
    }
    if (m == "recenter_and_zoom")
    {
        result = call("set_rotation_centre", QVariantList() << p.value(0) << p.value(1) << p.value(2));
        call("set_zoom", QVariantList() << 30.0);
        return true;
    }

    // --- maps from phenix.refine and other programs
    if (m == "auto_load_maps" || m == "auto_load_resolve_map")
    {
        const bool resolve = (m == "auto_load_resolve_map");
        const QString f = p.size() > 1 ? arg(1) : QString(resolve ? "FP" : "2FOFCWT");
        const QString delf = (!resolve && p.size() > 2) ? arg(2) : QString("FOFCWT");
        const QString phi = p.size() > 3 ? arg(3) : QString(resolve ? "PHI" : "PH");
        result = autoMaps(arg(0), f, delf, phi);
        return true;
    }
    if (m == "load_phenix_refine_temp_files")
    {
        const QString dir = arg(0);
        const QString pdb = dir + "/tmp.refine.pdb";
        const QString mtz = dir + "/tmp.refine_maps.mtz";
        if (!existingFile(pdb) || !existingFile(mtz))
        {
            result = 0;
            return true;
        }
        call("update_model", QVariantList() << pdb);
        result = refineMaps(mtz, "2FOFCWT", "FOFCWT");
        return true;
    }
    if (m == "load_phenix_refine_final_files" || m == "load_phenix_refine_final_xn_files")
    {
        const QString dir = arg(0);
        if (!QFileInfo(dir).isDir())
        {
            result = 0;
            return true;
        }
        call("read_coordinates", QVariantList() << (dir + "/" + arg(1) + ".pdb"));
        const QString mtz = refineMtz(dir, arg(1));
        if (m == "load_phenix_refine_final_files")
        {
            result = refineMaps(mtz, "2FOFCWT", "FOFCWT");
        }
        else
        {
            result = refineMaps(mtz, "2FOFCWT_xray", "FOFCWT_xray");
            refineMaps(mtz, "2FOFCWT_neutron", "FOFCWT_neutron");
        }
        return true;
    }
    if (m == "load_refinement_maps")
    {
        result = refineMaps(arg(0), "2FOFCWT", "FOFCWT");
        return true;
    }
    if (m == "load_solve_map")
    {
        result = existingFile(arg(0)) ? anyMap(arg(0), "FP", "PHIB", "FOM", false) : 0;
        return true;
    }
    if (m == "load_resolve_map" || m == "load_autobuild_map")
    {
        const QString prefix = p.size() > 3 ? arg(3) : QString("/crystal/dataset");
        result = existingFile(arg(0))
                 ? anyMap(arg(0), prefix + "/FP", prefix + "/PHIM", prefix + "/FOMM", flag(1)) : 0;
        return true;
    }
    if (m == "load_ccp4_style_map" || m == "load_new_resolve_map")
    {
        const QString prefix = p.size() > 3 ? arg(3) : QString("/crystal/dataset");
        result = existingFile(arg(0)) ? anyMap(arg(0), prefix + "/FWT", prefix + "/PHWT", "", flag(1)) : 0;
        return true;
    }
    if (m == "load_phaser_map")
    {
        result = existingFile(arg(0)) ? anyMap(arg(0), "FWT", p.size() > 1 ? arg(1) : QString("PHIFWT"), "", false) : 0;
        return true;
    }
    if (m == "load_phaser_mr_maps")
    {
        result = existingFile(arg(0))
                 ? (anyMap(arg(0), "FWT", "PHWT", "", false) && anyMap(arg(0), "DELFWT", "PHDELWT", "", true)) : 0;
        return true;
    }
    if (m == "load_fobs_map" || m == "load_comparison_map")
    {
        result = existingFile(arg(0)) ? anyMap(arg(0), arg(1), arg(2), arg(3), false) : 0;
        return true;
    }
    if (m == "load_any_map")
    {
        result = existingFile(arg(0)) ? anyMap(arg(0), arg(1), arg(2), arg(3), flag(4)) : 0;
        return true;
    }
    if (m == "load_fem_map")
    {
        result = existingFile(arg(0))
                 ? (anyMap(arg(0), arg(1), "PHI" + arg(1), "", false)
                    && anyMap(arg(0), "2mFoDFc", "PHI2mFoDFc", "", false)) : 0;
        return true;
    }
    if (m == "load_difference_map_coeffs" || m == "load_iso_diff_map_coeffs")
    {
        result = existingFile(arg(0)) ? anyMap(arg(0), arg(1), arg(2), "", true) : 0;
        return true;
    }
    if (m == "load_anom_map_coeffs")
    {
        result = existingFile(arg(0)) ? anyMap(arg(0), arg(1), arg(2), "", false) : 0;
        return true;
    }
    if (m == "load_ccp4_map" || m == "load_partial_model_and_map" || m == "load_partial_model_and_map_coeffs")
    {
        // CCP4-format map files need a model for the cell; only supported when one is loaded
        MIGLWidget *view = mainWindow_->ensureMIGLWidget();
        if (m == "load_partial_model_and_map_coeffs")
        {
            const int imol = call("read_coordinates", QVariantList() << p.value(0));
            result = (imol >= 0 && autoMaps(arg(1), "2FOFCWT", "FOFCWT", arg(2))) ? 1 : 0;
            return true;
        }
        if (m == "load_partial_model_and_map")
        {
            call("read_coordinates", QVariantList() << p.value(0));
        }
        result = 0;
        for (int i = (m == "load_ccp4_map" ? 0 : 1); i < p.size() && i < (m == "load_ccp4_map" ? 1 : 3); i++)
        {
            if (view && view->GetDisplaylist()->GetCurrentModel() && existingFile(arg(i)))
            {
                view->mapLoadfromfile(QFileInfo(arg(i)).absoluteFilePath().toStdString());
                result = 1;
            }
        }
        return true;
    }
    if (m == "load_current_build")
    {
        call("update_model", QVariantList() << p.value(1));
        result = call("load_resolve_map", QVariantList() << p.value(2));
        return true;
    }
    if (m == "load_current_overall_best" || m == "load_autobuild_overall_best")
    {
        const QString dir = arg(0);
        static const char *const names[] = {"overall_best.pdb", "overall_best_pdb_file.cif", "overall_best_pdb_file.pdb",
                                            "overall_best.cif", "working_best.pdb", "working_best.cif"};
        for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); i++)
        {
            if (existingFile(dir + "/" + names[i]))
            {
                call("update_model", QVariantList() << (dir + "/" + names[i]));
                break;
            }
        }
        result = call("load_ccp4_style_map", QVariantList() << (dir + "/overall_best_denmod_map_coeffs.mtz"));
        return true;
    }
    if (m == "load_superposed_models_and_maps")
    {
        mainWindow_->Debug("[Phenix XML-RPC] load_superposed_models_and_maps is not supported");
        result = 0;
        return true;
    }
    return false;
}
