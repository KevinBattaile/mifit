#ifndef mifit_ui_PhenixXmlRpcServer_h
#define mifit_ui_PhenixXmlRpcServer_h

#include <QByteArray>
#include <QHash>
#include <QTcpServer>
#include <QVariant>

class QTcpSocket;
class MIMainWindow;

// Minimal Coot-compatible XML-RPC server so Phenix can drive MIFit
// (HTTP POST /RPC2 or /, Content-Length framed <methodCall> bodies).
class PhenixXmlRpcServer : public QTcpServer
{
    Q_OBJECT
public:
    explicit PhenixXmlRpcServer(MIMainWindow *mainWindow);

    // Listens on 127.0.0.1:port and logs the address; false if the port is unavailable.
    bool start(quint16 port);

    // Executes one XML-RPC method and returns the <methodResponse> XML body.
    // Public so the dispatcher can be exercised without a socket.
    QByteArray handleRequestBody(const QByteArray &body);

private slots:
    void onNewConnection();
    void onReadyRead();
    void onDisconnected();

private:
    struct Call
    {
        QString method;
        QVariantList params;
        bool valid = false;
        QString error;
    };

    static Call parseMethodCall(const QByteArray &xml);
    static QByteArray faultResponse(int code, const QString &message);
    static QByteArray wrapResponse(const QByteArray &valueXml);

    QVariant dispatch(const Call &call);
    // Phenix 2.2 wxGUI2/Coot.py interface methods; returns false if m is not one of them.
    bool dispatchPhenix(const QString &m, const QVariantList &p, QVariant &result);
    bool processBuffer(QTcpSocket *socket);
    void sendHttp(QTcpSocket *socket, int status, const QByteArray &statusText, const QByteArray &body);

    MIMainWindow *mainWindow_;
    QHash<QTcpSocket*, QByteArray> buffers_;
};

#endif
