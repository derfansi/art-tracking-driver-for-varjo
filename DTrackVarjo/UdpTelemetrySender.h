#pragma once

#include <cstdint>  // uint64_t, uint32_t, uint16_t
#include <cstring>  // std::memset

#ifdef _WIN32
#include <winsock2.h>
#include <ws2tcpip.h>
#pragma comment(lib, "ws2_32.lib")
#endif

// --- Paketlayout für dein Telemetrie-UDP ---

#pragma pack(push, 1)
struct TelemetryPacket
{
    uint64_t arrival_ts_ns;  // z.B. DTrack/ART arrival time in ns
    uint64_t now_ts_ns;      // aktueller Hostzeitpunkt in ns
    uint32_t frame;          // Framecounter
};
#pragma pack(pop)

// --- UDP-Sender-Klasse ---

class UdpTelemetrySender
{
public:
    UdpTelemetrySender() = default;
    ~UdpTelemetrySender() { shutdown(); }

    // einmalig aufrufen (z.B. beim Init deines Drivers)
    bool init(const char* ip, uint16_t port);

    // optional beim Shutdown/Destruktor
    void shutdown();

    // Hotpath: kleines Paket fire-and-forget senden
    void send(uint64_t arrival_ts_ns, uint64_t now_ts_ns, uint32_t frame);

private:
#ifdef _WIN32
    SOCKET      sock_ = INVALID_SOCKET;
    sockaddr_in addr_{};
#endif
};

// -------- Inline-Implementierung --------

inline bool UdpTelemetrySender::init(const char* ip, uint16_t port)
{
#ifdef _WIN32
    WSADATA wsa{};
    if (WSAStartup(MAKEWORD(2, 2), &wsa) != 0) {
        return false;
    }

    sock_ = ::socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
    if (sock_ == INVALID_SOCKET) {
        WSACleanup();
        return false;
    }

    // non-blocking
    u_long mode = 1;
    if (ioctlsocket(sock_, FIONBIO, &mode) != 0) {
        ::closesocket(sock_);
        sock_ = INVALID_SOCKET;
        WSACleanup();
        return false;
    }

    std::memset(&addr_, 0, sizeof(addr_));
    addr_.sin_family = AF_INET;
    addr_.sin_port = htons(port);
    if (InetPtonA(AF_INET, ip, &addr_.sin_addr) != 1) {
        ::closesocket(sock_);
        sock_ = INVALID_SOCKET;
        WSACleanup();
        return false;
    }

    return true;
#else
    (void)ip; (void)port;
    return false;
#endif
}

inline void UdpTelemetrySender::shutdown()
{
#ifdef _WIN32
    if (sock_ != INVALID_SOCKET) {
        ::closesocket(sock_);
        sock_ = INVALID_SOCKET;
    }
    WSACleanup();
#endif
}

inline void UdpTelemetrySender::send(
    uint64_t arrival_ts_ns,
    uint64_t now_ts_ns,
    uint32_t frame)
{
#ifdef _WIN32
    if (sock_ == INVALID_SOCKET)
        return;

    TelemetryPacket pkt{ arrival_ts_ns, now_ts_ns, frame };

    int r = ::sendto(
        sock_,
        reinterpret_cast<const char*>(&pkt),
        static_cast<int>(sizeof(pkt)),
        0,
        reinterpret_cast<const sockaddr*>(&addr_),
        sizeof(addr_)
    );

    // Non-blocking: Fehler (WSAEWOULDBLOCK etc.) ignorieren
    (void)r;
#else
    (void)arrival_ts_ns; (void)now_ts_ns; (void)frame;
#endif
}