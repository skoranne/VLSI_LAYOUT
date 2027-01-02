// viewer_ui.cpp - MAGVIEWER user interface: menu bar, prompt bar, language-model client, MCP server.
//
// Dear ImGui (third_party/imgui) draws a standard menu bar at the top of the window and a prompt bar
// at the bottom; the layout canvas (layer list, minimap, main view, status bar drawn by
// magviewer.f90) sits between them. magviewer.f90 publishes its state every frame (viewer_ui_set_*)
// and executes commands that the menus, the language model and MCP clients queue
// (viewer_ui_next_command / viewer_ui_command_done).
//
// Assistant (the prompt bar), modelled on the JuliaXLS GUI:
//   - a language-model server: Ollama (/api/chat) or any OpenAI-compatible server
//     (/v1/chat/completions), listed in MAGVIEWER_LLM, else ~/.magviewer/llm.json, else
//     ~/.juliaxls/llm.json (same format: {"default": name, "endpoints": [{name, kind, url, model,
//     timeout_s (at least 300), think (Ollama reasoning, default false), api_key_env}]}). The model gets the viewer tools below (function calling), so
//     "zoom to the SRAM macros" or "hide the metal layers" can act on the view.
//   - Claude (MCP): MAGVIEWER is an MCP server (Streamable HTTP, JSON responses) at
//     http://127.0.0.1:<port>/mcp, bearer token in ~/.magviewer/mcp_token (MAGVIEWER_MCP_TOKEN).
//     A prompt sent to "Claude (MCP)" is returned by the wait_for_user_message tool; Claude answers
//     with notify_user. Assistant > Connect Claude Code shows the `claude mcp add` command.
//     MAGVIEWER_MCP_PORT (default 8791) picks the port, MAGVIEWER_MCP=0 disables the server.
//   MAGVIEWER_PROMPT="..." sends one prompt after the first frame (tests); the conversation is also
//   printed to stdout as CHAT lines.
//   Prompts, and the view context when "context" is ticked, go only to the server you chose.
// MAGVIEWER_UI=0 turns the menus and the prompt bar off (the window is the canvas, as before).

#include "imgui.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"
#if !defined(__APPLE__) && __has_include(<GL/gl.h>)
#define VIEWER_UI_HAVE_GL2 1
#include "backends/imgui_impl_opengl2.h"
#endif
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>
#include <curl/curl.h>
#include <zlib.h>
#include "nlohmann/json.hpp"
#include "db/oas_nets.hpp"

#include <arpa/inet.h>
#include <netinet/in.h>
#include <spawn.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fcntl.h>
#include <cerrno>
#include <climits>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <deque>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using json = nlohmann::json;
extern "C" char** environ;

extern "C" {
// viewer_gl.c
int viewer_gfx_is_core(void);
void viewer_gl_set_canvas(int bottom, int top);
void viewer_gl_set_capture(int kbd, int mouse);
void viewer_push_key(int code, int mods);
void viewer_push_char(int c);
int viewer_read_pixels(unsigned char* rgb, int x, int y, int w, int h);
}

namespace {

// ------------------------------------------------------------------ state published by Fortran
struct LayerInfo { std::string label; float rgb[3] = {1, 1, 1}; bool visible = true; };
struct ViewState {
    std::string file, cell, hover, renderer;
    double design[4] = {0, 0, 0, 0};
    long long total_boxes = 0;
    double load_s = 0;
    double view[4] = {0, 0, 0, 0};
    double um_per_px = 0;
    double cursor[2] = {0, 0};
    bool in_view = false;
    long long boxes = 0;
    double frame_ms = 0;
    long long frame = 0;
    std::vector<LayerInfo> layers;
    std::vector<uint8_t> net_sel;   // selection mask; net names/flags live in oas_nets.cpp RadixTrie
    uint64_t net_sel_gen = 1;       // bumped whenever net_sel or filters change
    int net_selected_count = 0;
    bool net_hl_clock = false, net_hl_power = false, net_hl_ground = false, net_hl_special = false, net_hl_critical = false;
    std::string sample_power, sample_ground, sample_clock;
    bool net_show_special = true, net_show_clock = true, net_show_power = true, net_show_ground = true, net_show_signal = true, net_show_critical_only = false;
    int net_critical_count = 0;
};
std::mutex g_mu;                         // guards g_state, g_cmds, g_chat, g_user_msgs, g_capture
std::condition_variable g_cv;
ViewState g_state;

// ------------------------------------------------------------------ commands to Fortran
enum CmdKind { CMD_SET_VIEW = 1, CMD_FIT = 2, CMD_ZOOM = 3, CMD_CENTER = 4, CMD_LAYER = 5,
               CMD_ALL_LAYERS = 6, CMD_SOLO = 7, CMD_PLACEMENT_AT = 8, CMD_QUIT = 10, CMD_ERROR = 11,
               CMD_NET_FILTER = 20, CMD_NET_SELECT = 21, CMD_NET_RUN_STA = 22, CMD_NET_HIGHLIGHT_CAT = 23 };
struct Cmd {
    int id = 0, kind = 0;
    double a[4] = {0, 0, 0, 0};
    std::string s, result;
    bool taken = false, done = false;
    long long done_frame = 0;
};
std::deque<std::shared_ptr<Cmd>> g_cmds;
std::map<int, std::shared_ptr<Cmd>> g_taken;
int g_next_cmd = 1;

// Queue a command for the Fortran main loop and wait until it has run and one more frame has
// been published (so the state reflects it). Callable from any thread except the main one.
std::string run_cmd(int kind, double a0 = 0, double a1 = 0, double a2 = 0, double a3 = 0,
                    const std::string& s = std::string(), double timeout_s = 30) {
    auto c = std::make_shared<Cmd>();
    std::unique_lock<std::mutex> lk(g_mu);
    c->id = g_next_cmd++;
    c->kind = kind;
    c->a[0] = a0; c->a[1] = a1; c->a[2] = a2; c->a[3] = a3;
    c->s = s;
    g_cmds.push_back(c);
    glfwPostEmptyEvent();                        // wake the main loop if it waits for input
    auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds((long)(timeout_s * 1000));
    bool ok = g_cv.wait_until(lk, until, [&] { return c->done && g_state.frame > c->done_frame; });
    if (!ok) return c->done ? c->result : std::string("error: the viewer did not answer (busy loading?)");
    return c->result;
}

// ------------------------------------------------------------------ conversation
enum Who { WHO_USER, WHO_ASSISTANT, WHO_TOOL, WHO_ERROR, WHO_INFO };
struct ChatLine { Who who; std::string text; };
std::vector<ChatLine> g_chat;
std::deque<std::string> g_user_msgs;     // prompts for Claude (wait_for_user_message)
std::atomic<int> g_mcp_waiting{0};       // wait_for_user_message calls in progress
std::atomic<double> g_mcp_last_call{0};
std::atomic<bool> g_busy{false};
json g_history = json::array();          // local-model conversation (without the system prompt)

void chat(Who w, const std::string& t) {
    static const char* tag[] = {"USER", "ASSISTANT", "TOOL", "ERROR", "INFO"};
    printf("CHAT %s: %s\n", tag[w], t.c_str());     // the conversation also goes to the terminal / log
    fflush(stdout);
    std::lock_guard<std::mutex> lk(g_mu);
    g_chat.push_back({w, t});
    if (g_chat.size() > 400) g_chat.erase(g_chat.begin(), g_chat.begin() + 100);
}
double now_s() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ------------------------------------------------------------------ screenshots (PNG)
struct Capture { bool requested = false, done = false; int w = 0, h = 0; std::vector<unsigned char> rgb; };
Capture g_capture;
int g_canvas_bottom = 0, g_canvas_top = 0;   // prompt bar / menu bar heights in pixels

void png_chunk(std::string& out, const char* type, const unsigned char* data, size_t n) {
    unsigned char len[4] = {(unsigned char)(n >> 24), (unsigned char)(n >> 16), (unsigned char)(n >> 8), (unsigned char)n};
    out.append((const char*)len, 4);
    out.append(type, 4);
    if (n) out.append((const char*)data, n);
    uLong crc = crc32(0L, (const Bytef*)type, 4);
    if (n) crc = crc32(crc, data, (uInt)n);
    unsigned char c[4] = {(unsigned char)(crc >> 24), (unsigned char)(crc >> 16), (unsigned char)(crc >> 8), (unsigned char)crc};
    out.append((const char*)c, 4);
}
// rgb rows bottom to top (glReadPixels order) -> PNG bytes
std::string encode_png(const std::vector<unsigned char>& rgb, int w, int h) {
    std::vector<unsigned char> raw((size_t)(w * 3 + 1) * h);
    for (int r = 0; r < h; ++r) {
        unsigned char* d = &raw[(size_t)r * (w * 3 + 1)];
        d[0] = 0;
        memcpy(d + 1, &rgb[(size_t)(h - 1 - r) * w * 3], (size_t)w * 3);
    }
    uLongf zn = compressBound((uLong)raw.size());
    std::vector<unsigned char> z(zn);
    compress2(z.data(), &zn, raw.data(), (uLong)raw.size(), 6);
    std::string out("\x89PNG\r\n\x1a\n", 8);
    unsigned char ihdr[13] = {(unsigned char)(w >> 24), (unsigned char)(w >> 16), (unsigned char)(w >> 8), (unsigned char)w,
                              (unsigned char)(h >> 24), (unsigned char)(h >> 16), (unsigned char)(h >> 8), (unsigned char)h,
                              8, 2, 0, 0, 0};
    png_chunk(out, "IHDR", ihdr, 13);
    png_chunk(out, "IDAT", z.data(), zn);
    png_chunk(out, "IEND", nullptr, 0);
    return out;
}
std::string base64(const std::string& in) {
    static const char* T = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    out.reserve((in.size() + 2) / 3 * 4);
    size_t i = 0;
    for (; i + 2 < in.size(); i += 3) {
        unsigned v = ((unsigned char)in[i] << 16) | ((unsigned char)in[i + 1] << 8) | (unsigned char)in[i + 2];
        out += T[v >> 18]; out += T[(v >> 12) & 63]; out += T[(v >> 6) & 63]; out += T[v & 63];
    }
    if (i + 1 == in.size()) {
        unsigned v = (unsigned char)in[i] << 16;
        out += T[v >> 18]; out += T[(v >> 12) & 63]; out += "==";
    } else if (i + 2 == in.size()) {
        unsigned v = ((unsigned char)in[i] << 16) | ((unsigned char)in[i + 1] << 8);
        out += T[v >> 18]; out += T[(v >> 12) & 63]; out += T[(v >> 6) & 63]; out += '=';
    }
    return out;
}
// Ask the main thread for the canvas (layout area, without menus and prompt bar) as PNG.
bool capture_png(std::string& png, int& w, int& h) {
    std::unique_lock<std::mutex> lk(g_mu);
    g_capture = Capture();
    g_capture.requested = true;
    glfwPostEmptyEvent();
    bool ok = g_cv.wait_for(lk, std::chrono::seconds(10), [] { return g_capture.done; });
    if (!ok || g_capture.w <= 0) return false;
    w = g_capture.w; h = g_capture.h;
    std::vector<unsigned char> rgb;
    rgb.swap(g_capture.rgb);
    lk.unlock();
    png = encode_png(rgb, w, h);
    return true;
}

// ------------------------------------------------------------------ files and settings
std::string home_dir() { const char* h = getenv("HOME"); return h ? h : "."; }
std::string mv_dir() {
    std::string d = home_dir() + "/.magviewer";
    mkdir(d.c_str(), 0700);
    return d;
}
bool read_file(const std::string& p, std::string& out) {
    std::ifstream f(p, std::ios::binary);
    if (!f) return false;
    std::stringstream ss;
    ss << f.rdbuf();
    out = ss.str();
    return true;
}

struct Endpoint { std::string name, kind = "ollama", url, model, key_env; double timeout_s = 300; bool think = false; };
std::vector<Endpoint> g_eps;
int g_ep = 0;                    // selected: 0..n-1 an endpoint, n = Claude (MCP)
std::string g_llm_path;          // where the list was read from (saved to ~/.magviewer/llm.json)

void load_llm() {
    g_eps.clear();
    std::vector<std::string> paths;
    if (const char* e = getenv("MAGVIEWER_LLM")) paths.push_back(e);
    paths.push_back(home_dir() + "/.magviewer/llm.json");
    paths.push_back(home_dir() + "/.juliaxls/llm.json");
    std::string def;
    for (auto& p : paths) {
        std::string txt;
        if (!read_file(p, txt)) continue;
        try {
            json j = json::parse(txt);
            def = j.value("default", "");
            for (auto& e : j.value("endpoints", json::array())) {
                Endpoint ep;
                ep.name = e.value("name", "");
                ep.kind = e.value("kind", "ollama");
                ep.url = e.value("url", "");
                ep.model = e.value("model", "");
                ep.key_env = e.value("api_key_env", "");
                ep.timeout_s = std::max(300.0, e.value("timeout_s", 300.0));   // tool rounds on local models are slow
                ep.think = e.value("think", false);
                while (!ep.url.empty() && ep.url.back() == '/') ep.url.pop_back();
                if (!ep.name.empty() && !ep.url.empty()) g_eps.push_back(ep);
            }
            g_llm_path = p;
            break;
        } catch (...) {
            fprintf(stderr, "MAGVIEWER: cannot parse %s\n", p.c_str());
        }
    }
    if (g_eps.empty()) {
        Endpoint ep;
        ep.name = "spark"; ep.kind = "ollama"; ep.url = "http://spark-bc08.local:11434"; ep.model = "qwen3-coder:latest";
        g_eps.push_back(ep);
        def = "spark";
    }
    g_ep = 0;
    for (size_t i = 0; i < g_eps.size(); ++i) if (g_eps[i].name == def) g_ep = (int)i;
}
std::string save_llm() {
    json j;
    j["default"] = g_ep < (int)g_eps.size() ? g_eps[g_ep].name : (g_eps.empty() ? "" : g_eps[0].name);
    j["endpoints"] = json::array();
    for (auto& e : g_eps) {
        json o = {{"name", e.name}, {"kind", e.kind}, {"url", e.url}, {"model", e.model}, {"timeout_s", e.timeout_s}};
        if (e.think) o["think"] = true;
        if (!e.key_env.empty()) o["api_key_env"] = e.key_env;
        j["endpoints"].push_back(o);
    }
    std::string p = mv_dir() + "/llm.json";
    std::ofstream f(p);
    f << j.dump(1) << "\n";
    g_llm_path = p;
    return p;
}

// ------------------------------------------------------------------ HTTP client (libcurl)
size_t curl_sink(char* p, size_t sz, size_t n, void* ud) { ((std::string*)ud)->append(p, sz * n); return sz * n; }
// Returns the HTTP status (0 on a transport error, message in err).
long http(const std::string& method, const std::string& url, const std::string& body, const Endpoint& ep,
          double timeout_s, std::string& out, std::string& err) {
    CURL* c = curl_easy_init();
    if (!c) { err = "curl init failed"; return 0; }
    struct curl_slist* h = nullptr;
    h = curl_slist_append(h, "Content-Type: application/json");
    std::string auth;
    if (!ep.key_env.empty()) {
        if (const char* k = getenv(ep.key_env.c_str())) {
            auth = std::string("Authorization: Bearer ") + k;
            h = curl_slist_append(h, auth.c_str());
        }
    }
    curl_easy_setopt(c, CURLOPT_URL, url.c_str());
    curl_easy_setopt(c, CURLOPT_HTTPHEADER, h);
    curl_easy_setopt(c, CURLOPT_WRITEFUNCTION, curl_sink);
    curl_easy_setopt(c, CURLOPT_WRITEDATA, &out);
    curl_easy_setopt(c, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(c, CURLOPT_TIMEOUT, (long)timeout_s);
    curl_easy_setopt(c, CURLOPT_NOSIGNAL, 1L);
    if (method == "POST") {
        curl_easy_setopt(c, CURLOPT_POST, 1L);
        curl_easy_setopt(c, CURLOPT_POSTFIELDS, body.c_str());
        curl_easy_setopt(c, CURLOPT_POSTFIELDSIZE, (long)body.size());
    }
    CURLcode rc = curl_easy_perform(c);
    long status = 0;
    if (rc != CURLE_OK) err = curl_easy_strerror(rc);
    else curl_easy_getinfo(c, CURLINFO_RESPONSE_CODE, &status);
    curl_slist_free_all(h);
    curl_easy_cleanup(c);
    return status;
}
std::string openai_base(const Endpoint& e) {
    std::string u = e.url;
    if (u.size() >= 3 && u.compare(u.size() - 3, 3, "/v1") == 0) return u;
    return u + "/v1";
}

// ------------------------------------------------------------------ tools
struct Tool { const char* name; const char* desc; const char* schema; bool mcp_only; };
const Tool TOOLS[] = {
    {"get_context", "What the viewer shows now: file, cell, view box and scale (um), cursor position, the "
                    "placement under the cursor, design extent and box count, and the layers with their visibility.",
     R"({"type":"object","properties":{}})", false},
    {"list_layers", "The layers in the order of the layer list: index (1-based), name (OASIS LAYERNAME and/or "
                    "layer/datatype such as 68/20), colour and visibility.",
     R"({"type":"object","properties":{}})", false},
    {"set_view", "Show the rectangle x1,y1 - x2,y2 (micrometres, layout coordinates); the aspect ratio of the "
                 "window is kept, so the result may show a little more.",
     R"({"type":"object","properties":{"x1":{"type":"number"},"y1":{"type":"number"},"x2":{"type":"number"},"y2":{"type":"number"}},"required":["x1","y1","x2","y2"]})", false},
    {"fit_view", "Show the whole layout.", R"({"type":"object","properties":{}})", false},
    {"zoom", "Zoom about the centre of the view: factor 2 shows half the width (zoom in), 0.5 twice the width.",
     R"({"type":"object","properties":{"factor":{"type":"number"}},"required":["factor"]})", false},
    {"center_view", "Move the view so (x, y) in micrometres is in the centre, keeping the scale.",
     R"({"type":"object","properties":{"x":{"type":"number"},"y":{"type":"number"}},"required":["x","y"]})", false},
    {"set_layers", "Change layer visibility. Layers are given by index (1-based) or name, e.g. \"68/20\" or "
                   "\"met1\". all: \"on\" or \"off\" first; then show and hide lists; solo shows only that layer.",
     R"({"type":"object","properties":{"all":{"type":"string","enum":["on","off"]},"show":{"type":"array","items":{"type":["string","integer"]}},"hide":{"type":"array","items":{"type":["string","integer"]}},"solo":{"type":["string","integer"]}}})", false},
    {"placement_at", "In a hierarchical (cell) view: the placement (instance name, cell, origin, orientation) "
                     "at (x, y) in micrometres.",
     R"({"type":"object","properties":{"x":{"type":"number"},"y":{"type":"number"}},"required":["x","y"]})", false},
    {"goto_error", "With an error overlay (--errors FILE.oas from db_netxcheck / MAGPARSER exec netxcheck): "
                   "show error number index (1-based), or the next (step 1) / previous (step -1) one, or with "
                   "x, y the error at that point (micrometres). Returns the error: kind (SHORT, OPEN, GAP, "
                   "PIN_CONFLICT, UNCONNECTED_PIN), both net names, layers, shapes and location.",
     R"({"type":"object","properties":{"index":{"type":"integer"},"step":{"type":"integer"},"x":{"type":"number"},"y":{"type":"number"}}})", false},
    {"list_nets", "List nets from a loaded DEF2OASIS data-lake OASIS (name, use, flags: special/clock/power/ground/critical, connections). Optional filter: \"critical\", \"clock\", \"power\", \"ground\", \"special\", \"signal\" or a substring.",
     R"({"type":"object","properties":{"filter":{"type":"string"},"limit":{"type":"integer"}}})", false},
    {"set_nets", "Filter nets on the layout canvas (applied after Hierarchy and Layer visibility: Hierarchy > Layer > Net). "
                 "hide_signal: true hides all SIGNAL nets; reset: true restores all nets; purpose: \"power\", \"ground\", \"clock\", \"special\", or \"critical\" selects that net purpose on visible layers; net: exact net name (e.g. \"VDD\", \"VSS\", \"clk\") selects/unselects it.",
     R"({"type":"object","properties":{"hide_signal":{"type":"boolean"},"reset":{"type":"boolean"},"purpose":{"type":"string","enum":["power","ground","clock","special","critical"]},"on":{"type":"boolean"},"solo":{"type":"boolean"},"net":{"type":"string"}}})", false},
    {"run_sta", "Run STA critical-net marking. Uses MAGVIEWER_STA_CMD env (command, %s = OASIS path) or marks from an optional critical-nets file path argument.",
     R"({"type":"object","properties":{"path":{"type":"string"}}})", false},
    {"screenshot", "An image of the layout area as it is drawn now (PNG). Optional path also saves it to a file.",
     R"({"type":"object","properties":{"path":{"type":"string"}}})", false},
    {"notify_user", "Show a message to the user in the MAGVIEWER prompt bar.",
     R"({"type":"object","properties":{"text":{"type":"string"}},"required":["text"]})", true},
    {"wait_for_user_message", "Wait for the next message the user types in the MAGVIEWER prompt bar (with "
                              "\"Claude (MCP)\" selected). Returns the message and the view context at that moment.",
     R"({"type":"object","properties":{"timeout_s":{"type":"number"}}})", true},
};

json state_json() {
    std::lock_guard<std::mutex> lk(g_mu);
    const ViewState& s = g_state;
    json layers = json::array();
    for (size_t i = 0; i < s.layers.size(); ++i)
        layers.push_back({{"index", (int)i + 1}, {"name", s.layers[i].label}, {"visible", s.layers[i].visible}});
    json j = {
        {"file", s.file}, {"cell", s.cell}, {"renderer", s.renderer},
        {"design_extent_um", {s.design[0], s.design[1], s.design[2], s.design[3]}},
        {"design_boxes", s.total_boxes}, {"load_s", s.load_s},
        {"view_um", {s.view[0], s.view[1], s.view[2], s.view[3]}}, {"um_per_pixel", s.um_per_px},
        {"boxes_drawn", s.boxes}, {"layers", layers}};
    if (s.in_view) j["cursor_um"] = {s.cursor[0], s.cursor[1]};
    if (!s.hover.empty()) j["placement_under_cursor"] = s.hover;
    return j;
}

// index (1-based) of a layer given as a number or a name; 0 if unknown
int resolve_layer(const json& v) {
    std::lock_guard<std::mutex> lk(g_mu);
    int n = (int)g_state.layers.size();
    if (v.is_number_integer()) { int i = v.get<int>(); return (i >= 1 && i <= n) ? i : 0; }
    if (!v.is_string()) return 0;
    std::string t = v.get<std::string>();
    if (!t.empty() && std::all_of(t.begin(), t.end(), ::isdigit)) { int i = atoi(t.c_str()); return (i >= 1 && i <= n) ? i : 0; }
    auto lower = [](std::string x) { for (auto& ch : x) ch = (char)tolower(ch); return x; };
    std::string lt = lower(t);
    for (int i = 0; i < n; ++i) {             // whole word of the label: "li1  67/20" matches li1 and 67/20
        std::istringstream ws(lower(g_state.layers[i].label));
        std::string w;
        while (ws >> w) if (w == lt) return i + 1;
    }
    return 0;
}

struct ToolOut { std::string text; std::string png_b64; bool error = false; };

std::string num(double v) { char b[64]; snprintf(b, sizeof b, "%.4f", v); return b; }

ToolOut exec_tool(const std::string& name, const json& args) {
    ToolOut o;
    auto getd = [&](const char* k, double d) { return args.contains(k) && args[k].is_number() ? args[k].get<double>() : d; };
    auto need = [&](std::initializer_list<const char*> ks) {
        for (auto k : ks) if (!args.contains(k) || !args[k].is_number()) { o.error = true; o.text = std::string("missing number: ") + k; return false; }
        return true;
    };
    if (name == "get_context") { o.text = state_json().dump(1); }
    else if (name == "list_layers") { o.text = state_json()["layers"].dump(1); }
    else if (name == "set_view") {
        if (!need({"x1", "y1", "x2", "y2"})) return o;
        o.text = run_cmd(CMD_SET_VIEW, args["x1"], args["y1"], args["x2"], args["y2"]);
        if (!o.text.rfind("error", 0)) o.error = true; else o.text += "\nview_um " + state_json()["view_um"].dump();
    } else if (name == "fit_view") {
        o.text = run_cmd(CMD_FIT) + "\nview_um " + state_json()["view_um"].dump();
    } else if (name == "zoom") {
        if (!need({"factor"})) return o;
        double f = getd("factor", 1);
        if (f <= 0) { o.error = true; o.text = "factor must be > 0"; return o; }
        o.text = run_cmd(CMD_ZOOM, f) + "\nview_um " + state_json()["view_um"].dump();
    } else if (name == "center_view") {
        if (!need({"x", "y"})) return o;
        o.text = run_cmd(CMD_CENTER, args["x"], args["y"]) + "\nview_um " + state_json()["view_um"].dump();
    } else if (name == "set_layers") {
        std::vector<std::string> bad;
        if (args.contains("all") && args["all"].is_string()) run_cmd(CMD_ALL_LAYERS, args["all"] == "on" ? 1 : 0);
        for (const char* key : {"show", "hide"}) {
            if (!args.contains(key) || !args[key].is_array()) continue;
            for (auto& v : args[key]) {
                int i = resolve_layer(v);
                if (!i) { bad.push_back(v.dump()); continue; }
                run_cmd(CMD_LAYER, i, strcmp(key, "show") == 0 ? 1 : 0);
            }
        }
        if (args.contains("solo")) {
            int i = resolve_layer(args["solo"]);
            if (i) run_cmd(CMD_SOLO, i); else bad.push_back(args["solo"].dump());
        }
        json vis = json::array();
        for (auto& l : state_json()["layers"]) if (l["visible"].get<bool>()) vis.push_back(l["name"]);
        o.text = "visible layers: " + vis.dump();
        if (!bad.empty()) {
            std::string b;
            for (auto& x : bad) b += (b.empty() ? "" : ", ") + x;
            o.text += "\nunknown layers: " + b + " (see list_layers)";
        }
    } else if (name == "placement_at") {
        if (!need({"x", "y"})) return o;
        o.text = run_cmd(CMD_PLACEMENT_AT, args["x"], args["y"]);
    } else if (name == "goto_error") {
        // a0: mode (1 index, 2 step, 3 at point), a1..a2: values
        if (args.contains("x") && args.contains("y")) o.text = run_cmd(CMD_ERROR, 3, args["x"], args["y"]);
        else if (args.contains("index")) o.text = run_cmd(CMD_ERROR, 1, args["index"]);
        else o.text = run_cmd(CMD_ERROR, 2, args.value("step", 1));
    } else if (name == "screenshot") {
        std::string png; int w = 0, h = 0;
        if (!capture_png(png, w, h)) { o.error = true; o.text = "screenshot failed"; return o; }
        o.png_b64 = base64(png);
        o.text = "layout area " + std::to_string(w) + " x " + std::to_string(h) + " pixels";
        if (args.contains("path") && args["path"].is_string()) {
            std::string p = args["path"];
            std::ofstream f(p, std::ios::binary);
            if (f) { f.write(png.data(), (std::streamsize)png.size()); o.text += ", saved to " + p; }
            else o.text += ", could not write " + p;
        }
    } else if (name == "list_nets") {
        std::string filt = args.value("filter", std::string());
        int limit = std::max(1, std::min(5000, (int)args.value("limit", 500)));
        std::string lf = filt; for (auto& c: lf) c=(char)tolower((unsigned char)c);
        std::vector<uint8_t> nsel; { std::lock_guard<std::mutex> lk(g_mu); nsel = g_state.net_sel; }
        const int ntot = (int)oas_nets_count();
        json arr = json::array(); int n=0;
        for (int i = 0; i < ntot; ++i) {
            const int fl = (int)oas_nets_flags(i);
            const bool isCrit=(fl&16)!=0, isClk=(fl&2)!=0, isPw=(fl&4)!=0, isGd=(fl&8)!=0, isSp=(fl&1)!=0;
            const char* nm_c = oas_nets_name(i);
            if (!lf.empty()) {
                bool cat = (lf=="critical"&&isCrit)||(lf=="clock"&&isClk)||(lf=="power"&&isPw)||(lf=="ground"&&isGd)||(lf=="special"&&isSp)||(lf=="signal"&&!isSp&&!isClk);
                if (!cat) {
                    std::string ln = nm_c ? nm_c : "";
                    for (auto& c : ln) c = (char)tolower((unsigned char)c);
                    if (ln.find(lf) == std::string::npos) continue;
                }
            }
            const char* use_c = oas_nets_use(i);
            const bool sel = (size_t)i < nsel.size() && nsel[(size_t)i] != 0;
            arr.push_back({{"index",i+1},{"name",nm_c ? nm_c : ""},{"use",use_c ? use_c : ""},{"special",isSp},{"clock",isClk},{"power",isPw},{"ground",isGd},{"critical",isCrit},{"connections",(int)oas_nets_nconn(i)},{"selected",sel}});
            if (++n >= limit) break;
        }
        o.text = json({{"count",ntot},{"shown",(int)arr.size()},{"nets",arr}}).dump(1);
    } else if (name == "set_nets") {
        std::vector<std::string> msgs;
        if (args.value("reset", false)) msgs.push_back(run_cmd(CMD_NET_HIGHLIGHT_CAT, 99, 0));
        if (args.contains("hide_signal") && args["hide_signal"].is_boolean()) {
            bool hs = args["hide_signal"].get<bool>();
            msgs.push_back(run_cmd(CMD_NET_FILTER, 0, hs ? 0 : 1));
        }
        if (args.contains("purpose") && args["purpose"].is_string()) {
            std::string p = args["purpose"].get<std::string>();
            bool on = args.value("on", true);
            bool solo = args.value("solo", false);
            int cat = p == "clock" ? 1 : p == "power" ? 2 : p == "ground" ? 3 : p == "special" ? 4 : p == "critical" ? 5 : 0;
            if (cat > 0) msgs.push_back(run_cmd(CMD_NET_HIGHLIGHT_CAT, cat, on ? 1 : 0, solo ? 1 : 0));
        }
        if (args.contains("net") && args["net"].is_string()) {
            std::string target = args["net"].get<std::string>();
            bool on = args.value("on", true);
            if (args.value("solo", false)) run_cmd(CMD_NET_HIGHLIGHT_CAT, 98, 0);
            const int ntot = (int)oas_nets_count();
            int found = -1;
            for (int i = 0; i < ntot; ++i) {
                const char* nm_c = oas_nets_name(i);
                if (nm_c && target == nm_c) { found = i; break; }
            }
            if (found >= 0) msgs.push_back(run_cmd(CMD_NET_SELECT, found, on ? 1 : 0));
            else { o.error = true; msgs.push_back("no net named " + target); }
        }
        for (size_t i = 0; i < msgs.size(); ++i) o.text += (i ? "; " : "") + msgs[i];
        if (o.text.empty()) o.text = "no change";
    } else if (name == "run_sta") {
        if (args.contains("path") && args["path"].is_string()) {
            // mark from file: pass path via command string mechanism
            o.text = run_cmd(CMD_NET_RUN_STA, 1, 0, 0, 0, args["path"].get<std::string>());
        } else {
            o.text = run_cmd(CMD_NET_RUN_STA, 0, 0);
        }
    } else if (name == "notify_user") {
        chat(WHO_ASSISTANT, "Claude: " + args.value("text", std::string()));
        o.text = "shown";
    } else if (name == "wait_for_user_message") {
        double t = std::max(1.0, std::min(3600.0, getd("timeout_s", 300)));
        g_mcp_waiting++;
        std::unique_lock<std::mutex> lk(g_mu);
        bool got = g_cv.wait_for(lk, std::chrono::milliseconds((long)(t * 1000)), [] { return !g_user_msgs.empty(); });
        std::string m;
        if (got) { m = g_user_msgs.front(); g_user_msgs.pop_front(); }
        lk.unlock();
        g_mcp_waiting--;
        if (!got) { o.text = "no message within " + num(t) + " s; call again to keep waiting"; return o; }
        o.text = json({{"message", m}, {"context", state_json()}}).dump(1);
    } else {
        o.error = true;
        o.text = "unknown tool " + name;
    }
    return o;
}

// ------------------------------------------------------------------ language-model conversation
const char* SYSTEM_PROMPT =
    "You are the assistant built into MAGVIEWER, a viewer for VLSI layouts (Magic, GDSII, OASIS). "
    "Coordinates are in micrometres (um). You can change what the viewer shows with the tools: set_view, "
    "fit_view, zoom, center_view, set_layers, goto_error, run_sta, and read it with get_context, list_layers, list_nets, placement_at. "
    "When the user refers to 'this' or 'here', use the context or call get_context. Answer briefly and "
    "say what you changed.";

json tools_for_llm() {
    json a = json::array();
    for (auto& t : TOOLS) {
        if (t.mcp_only || !strcmp(t.name, "screenshot")) continue;     // text models cannot look at images
        a.push_back({{"type", "function"}, {"function", {{"name", t.name}, {"description", t.desc}, {"parameters", json::parse(t.schema)}}}});
    }
    return a;
}

void llm_worker(Endpoint ep, std::string prompt, bool with_ctx) {
    json msgs = json::array();
    msgs.push_back({{"role", "system"}, {"content", SYSTEM_PROMPT}});
    for (auto& m : g_history) msgs.push_back(m);
    std::string user = prompt;
    if (with_ctx) user += "\n\n[viewer context]\n" + state_json().dump();
    json um = {{"role", "user"}, {"content", user}};
    msgs.push_back(um);
    std::vector<json> added{um};
    bool ollama = ep.kind == "ollama";
    for (int round = 0; round < 8; ++round) {
        json body = {{"model", ep.model}, {"messages", msgs}, {"tools", tools_for_llm()}, {"stream", false}};
        if (ollama) body["think"] = ep.think;    // Qwen3-style reasoning: off unless "think": true
        std::string out, err;
        std::string url = ollama ? ep.url + "/api/chat" : openai_base(ep) + "/chat/completions";
        long st = http("POST", url, body.dump(), ep, ep.timeout_s, out, err);
        if (st != 200) {
            std::string why = st ? ("HTTP " + std::to_string(st) + ": " + out.substr(0, 300)) : err;
            chat(WHO_ERROR, ep.name + " (" + url + "): " + why);
            break;
        }
        json r;
        try { r = json::parse(out); } catch (...) { chat(WHO_ERROR, "unreadable answer from " + ep.name); break; }
        json msg = ollama ? r.value("message", json::object())
                          : (r.contains("choices") && !r["choices"].empty() ? r["choices"][0].value("message", json::object()) : json::object());
        std::string content = msg.value("content", "");
        json calls = msg.contains("tool_calls") && msg["tool_calls"].is_array() ? msg["tool_calls"] : json::array();
        json am = {{"role", "assistant"}, {"content", content}};
        if (!calls.empty()) am["tool_calls"] = calls;
        msgs.push_back(am);
        added.push_back(am);
        if (!content.empty()) {
            // reasoning models wrap their thinking in <think>...</think>: show the answer only
            size_t e = content.find("</think>");
            std::string shown = e == std::string::npos ? content : content.substr(e + 8);
            while (!shown.empty() && (shown[0] == '\n' || shown[0] == ' ')) shown.erase(0, 1);
            if (!shown.empty()) chat(WHO_ASSISTANT, shown);
        }
        if (calls.empty()) break;
        for (auto& c : calls) {
            json fn = c.value("function", json::object());
            std::string nm = fn.value("name", "");
            json args = fn.contains("arguments") ? fn["arguments"] : json::object();
            if (args.is_string()) { try { args = json::parse(args.get<std::string>()); } catch (...) { args = json::object(); } }
            if (args.is_null()) args = json::object();
            chat(WHO_TOOL, "-> " + nm + " " + args.dump());
            ToolOut t = exec_tool(nm, args);
            std::string res = (t.error ? "error: " : "") + t.text;
            json tm = ollama ? json{{"role", "tool"}, {"content", res}, {"tool_name", nm}}
                             : json{{"role", "tool"}, {"tool_call_id", c.value("id", "")}, {"content", res}};
            msgs.push_back(tm);
            added.push_back(tm);
        }
    }
    {
        std::lock_guard<std::mutex> lk(g_mu);
        for (auto& m : added) g_history.push_back(m);
        // keep the last ~40 messages, starting at a user message
        while (g_history.size() > 40) {
            g_history.erase(g_history.begin());
            while (!g_history.empty() && g_history[0].value("role", "") != "user") g_history.erase(g_history.begin());
        }
    }
    g_busy = false;
    glfwPostEmptyEvent();
}

// ------------------------------------------------------------------ MCP server (Streamable HTTP)
std::string g_token;
int g_mcp_port = 0;
std::atomic<bool> g_mcp_stop{false};
int g_listen_fd = -1;

std::string load_token() {
    if (const char* t = getenv("MAGVIEWER_MCP_TOKEN")) if (*t) return t;
    std::string p = mv_dir() + "/mcp_token", t;
    if (read_file(p, t)) {
        while (!t.empty() && isspace((unsigned char)t.back())) t.pop_back();
        if (t.size() >= 16) return t;
    }
    unsigned char b[24];
    int fd = open("/dev/urandom", O_RDONLY);
    if (fd < 0 || read(fd, b, sizeof b) != (ssize_t)sizeof b) { if (fd >= 0) close(fd); return ""; }
    close(fd);
    char hex[49];
    for (int i = 0; i < 24; ++i) snprintf(hex + 2 * i, 3, "%02x", b[i]);
    int wfd = open(p.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
    if (wfd >= 0) { ssize_t n = write(wfd, hex, 48); (void)n; close(wfd); }
    return hex;
}

json mcp_tools_list() {
    json a = json::array();
    for (auto& t : TOOLS) a.push_back({{"name", t.name}, {"description", t.desc}, {"inputSchema", json::parse(t.schema)}});
    return {{"tools", a}};
}

json mcp_handle(const json& m, bool& is_response) {
    is_response = m.contains("id");
    std::string method = m.value("method", "");
    json id = m.contains("id") ? m["id"] : json();
    auto ok = [&](json r) { return json{{"jsonrpc", "2.0"}, {"id", id}, {"result", r}}; };
    auto fail = [&](int code, const std::string& msg) { return json{{"jsonrpc", "2.0"}, {"id", id}, {"error", {{"code", code}, {"message", msg}}}}; };
    if (!is_response) return json();             // notifications (initialized, cancelled, ...)
    if (method == "initialize") {
        std::string pv = m.contains("params") ? m["params"].value("protocolVersion", "2025-03-26") : "2025-03-26";
        chat(WHO_INFO, "MCP client connected: " + (m.contains("params") && m["params"].contains("clientInfo") ? m["params"]["clientInfo"].value("name", "?") : std::string("?")));
        return ok({{"protocolVersion", pv}, {"capabilities", {{"tools", {{"listChanged", false}}}}},
                   {"serverInfo", {{"name", "magviewer"}, {"version", "1.0"}}},
                   {"instructions", "MAGVIEWER layout viewer. Coordinates are micrometres. Use get_context first; "
                                    "wait_for_user_message returns what the user types in the viewer's prompt bar "
                                    "(with 'Claude (MCP)' selected); answer with notify_user."}});
    }
    if (method == "ping") return ok(json::object());
    if (method == "tools/list") return ok(mcp_tools_list());
    if (method == "tools/call") {
        json p = m.value("params", json::object());
        std::string nm = p.value("name", "");
        json args = p.contains("arguments") && p["arguments"].is_object() ? p["arguments"] : json::object();
        g_mcp_last_call = now_s();
        if (nm != "wait_for_user_message" && nm != "notify_user") chat(WHO_TOOL, "[mcp] " + nm + " " + args.dump());
        ToolOut t = exec_tool(nm, args);
        json content = json::array();
        content.push_back({{"type", "text"}, {"text", t.text}});
        if (!t.png_b64.empty()) content.push_back({{"type", "image"}, {"data", t.png_b64}, {"mimeType", "image/png"}});
        return ok({{"content", content}, {"isError", t.error}});
    }
    return fail(-32601, "method not found: " + method);
}

void send_all(int fd, const std::string& s) {
    size_t off = 0;
    while (off < s.size()) {
        ssize_t n = send(fd, s.data() + off, s.size() - off, 0);
        if (n <= 0) return;
        off += (size_t)n;
    }
}
void http_reply(int fd, int code, const char* status, const std::string& body, const std::string& extra = "") {
    std::string h = "HTTP/1.1 " + std::to_string(code) + " " + status + "\r\n";
    if (!body.empty()) h += "Content-Type: application/json\r\n";
    h += "Content-Length: " + std::to_string(body.size()) + "\r\nConnection: close\r\n" + extra + "\r\n";
    send_all(fd, h + body);
}

void mcp_connection(int fd) {
    std::string req;
    char buf[65536];
    size_t hdr_end = std::string::npos;
    while (hdr_end == std::string::npos && req.size() < (1u << 20)) {
        ssize_t n = recv(fd, buf, sizeof buf, 0);
        if (n <= 0) { close(fd); return; }
        req.append(buf, (size_t)n);
        hdr_end = req.find("\r\n\r\n");
    }
    if (hdr_end == std::string::npos) { close(fd); return; }
    std::istringstream hs(req.substr(0, hdr_end));
    std::string line, method, path;
    std::getline(hs, line);
    { std::istringstream rl(line); rl >> method >> path; }
    std::map<std::string, std::string> hdr;
    while (std::getline(hs, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        size_t c = line.find(':');
        if (c == std::string::npos) continue;
        std::string k = line.substr(0, c), v = line.substr(c + 1);
        for (auto& ch : k) ch = (char)tolower(ch);
        while (!v.empty() && v[0] == ' ') v.erase(0, 1);
        hdr[k] = v;
    }
    size_t clen = hdr.count("content-length") ? (size_t)strtoull(hdr["content-length"].c_str(), nullptr, 10) : 0;
    std::string body = req.substr(hdr_end + 4);
    while (body.size() < clen) {
        ssize_t n = recv(fd, buf, sizeof buf, 0);
        if (n <= 0) break;
        body.append(buf, (size_t)n);
    }
    if (path.rfind("/mcp", 0) != 0) { http_reply(fd, 404, "Not Found", ""); close(fd); return; }
    if (hdr["authorization"] != "Bearer " + g_token) {
        http_reply(fd, 401, "Unauthorized", R"J({"error":"missing or wrong bearer token (~/.magviewer/mcp_token)"})J");
        close(fd); return;
    }
    if (method == "GET") { http_reply(fd, 405, "Method Not Allowed", "", "Allow: POST, DELETE\r\n"); close(fd); return; }
    if (method == "DELETE") { http_reply(fd, 200, "OK", ""); close(fd); return; }
    if (method != "POST") { http_reply(fd, 405, "Method Not Allowed", ""); close(fd); return; }
    json in;
    try { in = json::parse(body); }
    catch (...) { http_reply(fd, 400, "Bad Request", R"({"jsonrpc":"2.0","id":null,"error":{"code":-32700,"message":"parse error"}})"); close(fd); return; }
    json out = json::array();
    bool init = false;
    auto one = [&](const json& m) {
        bool resp = false;
        if (m.value("method", "") == "initialize") init = true;
        json r = mcp_handle(m, resp);
        if (resp) out.push_back(r);
    };
    if (in.is_array()) for (auto& m : in) one(m); else one(in);
    std::string extra;
    if (init) extra = "Mcp-Session-Id: magviewer-" + std::to_string(getpid()) + "-" + std::to_string((long long)now_s()) + "\r\n";
    if (out.empty()) http_reply(fd, 202, "Accepted", "", extra);
    else http_reply(fd, 200, "OK", in.is_array() ? out.dump() : out[0].dump(), extra);
    close(fd);
}

void mcp_server_loop() {
    while (!g_mcp_stop) {
        int fd = accept(g_listen_fd, nullptr, nullptr);
        if (fd < 0) { if (g_mcp_stop) break; continue; }
        std::thread(mcp_connection, fd).detach();
    }
}

bool start_mcp() {
    const char* e = getenv("MAGVIEWER_MCP");
    if (e && *e == '0') return false;
    g_token = load_token();
    if (g_token.empty()) { fprintf(stderr, "MAGVIEWER: no MCP token; MCP server off\n"); return false; }
    int base = 8791;
    if (const char* p = getenv("MAGVIEWER_MCP_PORT")) base = atoi(p);
    for (int port = base; port < base + 10; ++port) {
        int fd = socket(AF_INET, SOCK_STREAM, 0);
        if (fd < 0) return false;
        int one = 1;
        setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
        sockaddr_in a{};
        a.sin_family = AF_INET;
        a.sin_port = htons((uint16_t)port);
        a.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        if (bind(fd, (sockaddr*)&a, sizeof a) == 0 && listen(fd, 16) == 0) {
            g_listen_fd = fd;
            g_mcp_port = port;
            std::thread(mcp_server_loop).detach();
            printf("INFO: MCP server http://127.0.0.1:%d/mcp (token in ~/.magviewer/mcp_token)\n", port);
            fflush(stdout);
            return true;
        }
        close(fd);
    }
    fprintf(stderr, "MAGVIEWER: MCP server: ports %d..%d busy\n", base, base + 9);
    return false;
}

// ------------------------------------------------------------------ UI
GLFWwindow* g_win = nullptr;
bool g_ui = false, g_core = true;
bool g_show_log = false, g_with_ctx = true, g_focus_prompt = false;
std::string g_script_prompt;     // MAGVIEWER_PROMPT: sent once after the first frame (tests)
bool g_show_settings = false, g_show_connect = false, g_show_about = false, g_show_open = false, g_show_goto = false, g_show_nets = false;
char g_net_filter[128] = {};
char g_prompt[2048] = "";
char g_open_path[1024] = "";
bool g_open_flatten = false;
float g_goto[4] = {0, 0, 0, 0};
std::string g_settings_status;
std::vector<std::string> g_test_models;
std::mutex g_test_mu;
std::string g_exe_path;

std::string exe_path() {
    char b[PATH_MAX] = {0};
#ifdef __APPLE__
    uint32_t n = sizeof b;
    if (_NSGetExecutablePath(b, &n) != 0) return "MAGVIEWER.exe";
    char r[PATH_MAX];
    return realpath(b, r) ? r : b;
#else
    ssize_t n = readlink("/proc/self/exe", b, sizeof b - 1);
    return n > 0 ? std::string(b, (size_t)n) : "MAGVIEWER.exe";
#endif
}

void open_in_new_window(const std::string& path, bool flatten) {
    std::vector<std::string> args{g_exe_path, path, "64"};
    if (flatten) args.push_back("--flatten");
    std::vector<char*> argv;
    for (auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
    argv.push_back(nullptr);
    pid_t pid;
    int rc = posix_spawn(&pid, g_exe_path.c_str(), nullptr, nullptr, argv.data(), environ);
    chat(rc == 0 ? WHO_INFO : WHO_ERROR, rc == 0 ? "opening " + path + " in a new window" : "could not start " + g_exe_path);
}

void send_prompt() {
    std::string p = g_prompt;
    while (!p.empty() && isspace((unsigned char)p.back())) p.pop_back();
    if (p.empty()) return;
    g_prompt[0] = 0;
    g_show_log = true;
    chat(WHO_USER, p);
    if (g_ep >= (int)g_eps.size()) {                 // Claude (MCP)
        {
            std::lock_guard<std::mutex> lk(g_mu);
            g_user_msgs.push_back(p);
        }
        g_cv.notify_all();
        if (g_mcp_waiting == 0)
            chat(WHO_INFO, g_mcp_port ? "queued for Claude: it receives the message at its next wait_for_user_message "
                                        "(Assistant > Connect Claude Code)"
                                      : "the MCP server is off (MAGVIEWER_MCP=0)");
        return;
    }
    if (g_busy) { chat(WHO_INFO, "still answering the previous prompt"); return; }
    g_busy = true;
    std::thread(llm_worker, g_eps[g_ep], p, g_with_ctx).detach();
}

void test_endpoint(Endpoint ep) {
    std::string out, err;
    std::string url = ep.kind == "ollama" ? ep.url + "/api/tags" : openai_base(ep) + "/models";
    long st = http("GET", url, "", ep, 10, out, err);
    std::vector<std::string> models;
    std::string status;
    if (st == 200) {
        try {
            json j = json::parse(out);
            if (ep.kind == "ollama") for (auto& m : j.value("models", json::array())) models.push_back(m.value("name", ""));
            else for (auto& m : j.value("data", json::array())) models.push_back(m.value("id", ""));
            status = "reached " + url + ": " + std::to_string(models.size()) + " models";
        } catch (...) { status = "reached " + url + " but the answer is not JSON"; }
    } else status = st ? url + ": HTTP " + std::to_string(st) : url + ": " + err;
    std::lock_guard<std::mutex> lk(g_test_mu);
    g_settings_status = status;
    g_test_models = models;
}

void input_text(const char* label, std::string& s, float w = -1) {
    char b[512];
    snprintf(b, sizeof b, "%s", s.c_str());
    ImGui::SetNextItemWidth(w);
    if (ImGui::InputText(label, b, sizeof b)) s = b;
}

void draw_settings() {
    if (!g_show_settings) return;
    ImGui::SetNextWindowSize(ImVec2(720, 360), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Language models", &g_show_settings)) { ImGui::End(); return; }
    ImGui::TextWrapped("Servers the prompt bar may ask: Ollama, or any OpenAI-compatible server (vLLM, llama.cpp, "
                       "LM Studio, ...). A key is read from the named environment variable, never stored. "
                       "Saved to ~/.magviewer/llm.json.");
    ImGui::TextDisabled("read from: %s", g_llm_path.empty() ? "(built-in default)" : g_llm_path.c_str());
    ImGui::Separator();
    int remove = -1;
    for (size_t i = 0; i < g_eps.size(); ++i) {
        Endpoint& e = g_eps[i];
        ImGui::PushID((int)i);
        ImGui::RadioButton("##def", &g_ep, (int)i);
        ImGui::SameLine(); input_text("##name", e.name, 90);
        ImGui::SameLine();
        int k = e.kind == "openai" ? 1 : 0;
        ImGui::SetNextItemWidth(80);
        if (ImGui::Combo("##kind", &k, "ollama\0openai\0")) e.kind = k ? "openai" : "ollama";
        ImGui::SameLine(); input_text("##url", e.url, 230);
        ImGui::SameLine(); input_text("##model", e.model, 150);
        ImGui::SameLine();
        if (ImGui::Button("Test")) std::thread(test_endpoint, e).detach();
        ImGui::SameLine();
        if (ImGui::Button("x")) remove = (int)i;
        ImGui::Indent(28);
        ImGui::SetNextItemWidth(90);
        float t = (float)e.timeout_s;
        if (ImGui::InputFloat("timeout s", &t, 0, 0, "%.0f")) e.timeout_s = std::max(5.0f, std::min(600.0f, t));
        ImGui::SameLine(); ImGui::Checkbox("think", &e.think);
        ImGui::SameLine(); input_text("key env var (optional)", e.key_env, 160);
        ImGui::Unindent(28);
        ImGui::PopID();
    }
    if (remove >= 0) { g_eps.erase(g_eps.begin() + remove); if (g_ep >= (int)g_eps.size()) g_ep = 0; }
    if (ImGui::Button("Add")) { Endpoint e; e.name = "local"; e.url = "http://127.0.0.1:11434"; g_eps.push_back(e); }
    ImGui::SameLine();
    if (ImGui::Button("Save")) g_settings_status = "saved to " + save_llm();
    ImGui::SameLine();
    if (ImGui::Button("Reload")) { load_llm(); g_settings_status = "reloaded"; }
    {
        std::lock_guard<std::mutex> lk(g_test_mu);
        if (!g_settings_status.empty()) ImGui::TextWrapped("%s", g_settings_status.c_str());
        if (!g_test_models.empty() && g_ep < (int)g_eps.size()) {
            ImGui::Text("models (click to use for %s):", g_eps[g_ep].name.c_str());
            for (auto& m : g_test_models) if (ImGui::Selectable(m.c_str(), m == g_eps[g_ep].model)) g_eps[g_ep].model = m;
        }
    }
    ImGui::End();
}

std::string connect_command() {
    return "claude mcp add --transport http magviewer http://127.0.0.1:" + std::to_string(g_mcp_port) +
           "/mcp --header \"Authorization: Bearer $(cat ~/.magviewer/mcp_token)\"";
}

void draw_connect() {
    if (!g_show_connect) return;
    ImGui::SetNextWindowSize(ImVec2(760, 300), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Connect Claude Code", &g_show_connect)) { ImGui::End(); return; }
    if (!g_mcp_port) {
        ImGui::TextWrapped("The MCP server is off (MAGVIEWER_MCP=0, or no free port).");
    } else {
        ImGui::TextWrapped("MAGVIEWER is an MCP server at http://127.0.0.1:%d/mcp (this machine only). Register it "
                           "once with Claude Code:", g_mcp_port);
        std::string cmd = connect_command();
        ImGui::InputTextMultiline("##cmd", const_cast<char*>(cmd.c_str()), cmd.size() + 1, ImVec2(-1, 48), ImGuiInputTextFlags_ReadOnly);
        if (ImGui::Button("Copy command")) ImGui::SetClipboardText(cmd.c_str());
        ImGui::Spacing();
        ImGui::TextWrapped("Then, in Claude Code: \"Watch my MAGVIEWER prompt bar: call wait_for_user_message, act "
                           "with the viewer tools and answer with notify_user, then wait again.\" Pick \"Claude (MCP)\" "
                           "in the prompt bar and type. Claude can also look at the view (screenshot).");
        ImGui::Spacing();
        double last = g_mcp_last_call;
        if (last > 0) ImGui::Text("last tool call %.0f s ago%s", now_s() - last, g_mcp_waiting ? ", Claude is waiting for a message" : "");
        else ImGui::TextDisabled("no MCP client has called a tool yet");
        ImGui::TextDisabled("If the viewer was started on another port, use that port in the URL.");
    }
    ImGui::End();
}

void draw_about() {
    if (!g_show_about) return;
    if (ImGui::Begin("About MAGVIEWER", &g_show_about, ImGuiWindowFlags_AlwaysAutoResize)) {
        std::lock_guard<std::mutex> lk(g_mu);
        ImGui::Text("MAGVIEWER - layout viewer (Magic, GDSII, OASIS, KLBIN, SNAP)");
        ImGui::Text("file: %s", g_state.file.c_str());
        ImGui::Text("renderer: %s", g_state.renderer.c_str());
        ImGui::Text("Dear ImGui %s, GLFW %s", IMGUI_VERSION, glfwGetVersionString());
    }
    ImGui::End();
}

void draw_open() {
    if (!g_show_open) return;
    if (ImGui::Begin("Open layout", &g_show_open, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextWrapped("Opens the file in a new MAGVIEWER window.");
        ImGui::SetNextItemWidth(560);
        bool go = ImGui::InputText("path", g_open_path, sizeof g_open_path, ImGuiInputTextFlags_EnterReturnsTrue);
        ImGui::Checkbox("flatten the hierarchy (--flatten)", &g_open_flatten);
        if (ImGui::Button("Open") || go) {
            if (g_open_path[0]) { open_in_new_window(g_open_path, g_open_flatten); g_show_open = false; }
        }
    }
    ImGui::End();
}

void draw_goto() {
    if (!g_show_goto) return;
    if (ImGui::Begin("Go to", &g_show_goto, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::InputFloat4("x1 y1 x2 y2 (um)", g_goto, "%.3f");
        if (ImGui::Button("Show")) {
            float* v = g_goto;
            std::thread([v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3]] { run_cmd(CMD_SET_VIEW, v0, v1, v2, v3); }).detach();
        }
        ImGui::SameLine();
        if (ImGui::Button("Use current view")) {
            std::lock_guard<std::mutex> lk(g_mu);
            for (int i = 0; i < 4; ++i) g_goto[i] = (float)g_state.view[i];
        }
    }
    ImGui::End();
}

// queue a command from the UI thread without waiting
void post_cmd(int kind, double a0 = 0, double a1 = 0, double a2 = 0) {
    std::thread([=] { run_cmd(kind, a0, a1, a2); }).detach();
}

void draw_nets() {
    if (!g_show_nets) return;
    ImGui::SetNextWindowSize(ImVec2(680, 540), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Nets (data lake)", &g_show_nets)) { ImGui::End(); return; }
    std::vector<uint8_t> nsel;
    bool sp, ck, pw, gd, sg, co;
    bool h_ck, h_pw, h_gd, h_sp, h_cr;
    int nsel_cnt = 0;
    uint64_t sel_gen = 0;
    {
        std::lock_guard<std::mutex> lk(g_mu);
        nsel = g_state.net_sel;
        sel_gen = g_state.net_sel_gen;
        nsel_cnt = g_state.net_selected_count;
        sp = g_state.net_show_special; ck = g_state.net_show_clock; pw = g_state.net_show_power;
        gd = g_state.net_show_ground; sg = g_state.net_show_signal; co = g_state.net_show_critical_only;
        h_ck = g_state.net_hl_clock; h_pw = g_state.net_hl_power; h_gd = g_state.net_hl_ground;
        h_sp = g_state.net_hl_special; h_cr = g_state.net_hl_critical;
    }
    const int ntot = (int)oas_nets_count();
    int32_t cats[6] = {0, 0, 0, 0, 0, 0}; // [signal, clock, power, ground, special_other, critical]
    oas_nets_category_counts(cats);
    const bool any_filter = (nsel_cnt > 0) || !sg || !pw || !gd || !ck || !sp || co;

    ImGui::Text("%d nets  (power %d, ground %d, clock %d, signal %d, critical %d)  |  %d selected",
                ntot, cats[2], cats[3], cats[1], cats[0], cats[5], nsel_cnt);
    ImGui::TextDisabled("Filter priority: 1. Hierarchy (cell/depth)  >  2. Layer visibility  >  3. Net (purpose / selection)");

    // Row 1: Select / isolate net purpose on currently visible layers
    ImGui::TextDisabled("Select purpose:"); ImGui::SameLine();
    if (ImGui::Checkbox("Power##hl_pw", &h_pw))  post_cmd(CMD_NET_HIGHLIGHT_CAT, 2, h_pw ? 1 : 0);
    ImGui::SameLine();
    if (ImGui::Checkbox("Ground##hl_gd", &h_gd)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 3, h_gd ? 1 : 0);
    ImGui::SameLine();
    if (ImGui::Checkbox("Clock##hl_ck", &h_ck))  post_cmd(CMD_NET_HIGHLIGHT_CAT, 1, h_ck ? 1 : 0);
    if (cats[4] > 0) {
        ImGui::SameLine();
        if (ImGui::Checkbox("Special##hl_sp", &h_sp)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 4, h_sp ? 1 : 0);
    }
    if (cats[5] > 0) {
        ImGui::SameLine();
        if (ImGui::Checkbox("Critical##hl_cr", &h_cr)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 5, h_cr ? 1 : 0);
    }
    ImGui::SameLine();
    ImGui::BeginDisabled(nsel_cnt == 0);
    if (ImGui::SmallButton("Clear Sel")) post_cmd(CMD_NET_HIGHLIGHT_CAT, 98, 0);
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::BeginDisabled(!any_filter);
    if (ImGui::SmallButton("Show All Nets")) post_cmd(CMD_NET_HIGHLIGHT_CAT, 99, 0);
    ImGui::EndDisabled();

    // Row 2: Net purpose visibility filter (applies to both canvas and list!)
    bool hide_sig = !sg;
    ImGui::TextDisabled("Filter:"); ImGui::SameLine();
    if (ImGui::Checkbox("Hide Signal Nets", &hide_sig)) post_cmd(CMD_NET_FILTER, 0, hide_sig ? 0 : 1);
    ImGui::SameLine();
    if (ImGui::Checkbox("power", &pw))   post_cmd(CMD_NET_FILTER, 2, pw ? 1 : 0); ImGui::SameLine();
    if (ImGui::Checkbox("ground", &gd))  post_cmd(CMD_NET_FILTER, 3, gd ? 1 : 0); ImGui::SameLine();
    if (ImGui::Checkbox("clock", &ck))   post_cmd(CMD_NET_FILTER, 1, ck ? 1 : 0); ImGui::SameLine();
    if (ImGui::Checkbox("special", &sp)) post_cmd(CMD_NET_FILTER, 4, sp ? 1 : 0); ImGui::SameLine();
    if (ImGui::Checkbox("critical only", &co)) post_cmd(CMD_NET_FILTER, 5, co ? 1 : 0);

    if (ImGui::Button("Run STA")) post_cmd(CMD_NET_RUN_STA, 0, 0);
    ImGui::SameLine(); ImGui::InputText("search", g_net_filter, sizeof g_net_filter);
    ImGui::Separator();
    ImGui::BeginChild("##nets", ImVec2(0,0), ImGuiChildFlags_Borders);

    // Cache filtered index list across frames (with POWER, GROUND, CLOCK, CRITICAL ordered first!)
    std::string filt = g_net_filter;
    for (auto& c : filt) c = (char)tolower((unsigned char)c);
    const int filter_bits = (sg ? 1 : 0) | (ck ? 2 : 0) | (pw ? 4 : 0) | (gd ? 8 : 0) | (sp ? 16 : 0) | (co ? 32 : 0);
    static std::vector<int> vis_idx;
    static int cache_ntot = -1, cache_fbits = -1;
    static uint64_t cache_gen = 0;
    static std::string cache_filt = "\x01";

    if (ntot != cache_ntot || filter_bits != cache_fbits || filt != cache_filt || sel_gen != cache_gen) {
        cache_ntot = ntot; cache_fbits = filter_bits; cache_filt = filt; cache_gen = sel_gen;
        vis_idx.clear();
        std::vector<int> pri_idx, sig_idx;
        for (int i = 0; i < ntot; ++i) {
            const int fl = (int)oas_nets_flags(i);
            bool isCrit = (fl & 16) != 0, isClk = (fl & 2) != 0, isPw = (fl & 4) != 0, isGd = (fl & 8) != 0, isSp = (fl & 1) != 0;
            if (co && !isCrit) continue;
            if (isPw && !pw) continue;
            if (isGd && !gd) continue;
            if (isClk && !ck) continue;
            if (isSp && !isPw && !isGd && !isClk && !sp) continue;
            if (!isSp && !isClk && !isPw && !isGd && !sg) continue;
            if (!filt.empty()) {
                const char* nm_c = oas_nets_name(i);
                std::string ln = nm_c ? nm_c : "";
                for (auto& c : ln) c = (char)tolower((unsigned char)c);
                if (ln.find(filt) == std::string::npos) continue;
            }
            if (isCrit || isPw || isGd || isClk || isSp) pri_idx.push_back(i);
            else sig_idx.push_back(i);
        }
        vis_idx.reserve(pri_idx.size() + sig_idx.size());
        vis_idx.insert(vis_idx.end(), pri_idx.begin(), pri_idx.end());
        vis_idx.insert(vis_idx.end(), sig_idx.begin(), sig_idx.end());
    }

    if (vis_idx.empty()) {
        ImGui::TextDisabled("(no nets match filter)");
    } else {
        ImGuiListClipper clipper;
        clipper.Begin((int)vis_idx.size());
        while (clipper.Step()) {
            for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
                const int i = vis_idx[(size_t)row];
                const int fl = (int)oas_nets_flags(i);
                bool isCrit = (fl & 16) != 0, isClk = (fl & 2) != 0, isPw = (fl & 4) != 0, isGd = (fl & 8) != 0, isSp = (fl & 1) != 0;
                const char* kind = isCrit?"CRIT": isPw?"PWR": isGd?"GND": isClk?"CLK": isSp?"SPEC":"SIG";
                ImVec4 col = isCrit?ImVec4(1,0.3f,0.7f,1): isPw?ImVec4(1,0.45f,0.35f,1): isGd?ImVec4(0.45f,0.75f,1,1): isClk?ImVec4(1,0.9f,0.3f,1): ImVec4(0.9f,0.9f,0.9f,1);
                ImGui::PushStyleColor(ImGuiCol_Text, col);
                const char* nm_c = oas_nets_name(i);
                const char* use_c = oas_nets_use(i);
                const bool sel = (size_t)i < nsel.size() && nsel[(size_t)i] != 0;
                char lab[384];
                if (use_c && use_c[0]) snprintf(lab, sizeof lab, "[%s] %s  (%s)##net%d", kind, nm_c ? nm_c : "", use_c, i);
                else snprintf(lab, sizeof lab, "[%s] %s##net%d", kind, nm_c ? nm_c : "", i);
                if (ImGui::Selectable(lab, sel)) post_cmd(CMD_NET_SELECT, (double)i, sel ? 0 : 1);
                ImGui::PopStyleColor();
            }
        }
    }
    ImGui::EndChild();
    ImGui::End();
}

void save_screenshot_file() {
    char name[64];
    time_t t = time(nullptr);
    strftime(name, sizeof name, "magviewer_%Y%m%d_%H%M%S.png", localtime(&t));
    std::string path = name;
    std::thread([path] {
        ToolOut o = exec_tool("screenshot", {{"path", path}});
        chat(o.error ? WHO_ERROR : WHO_INFO, o.text);
    }).detach();
}

void draw_menus() {
    if (!ImGui::BeginMainMenuBar()) return;
    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("Open...", "")) g_show_open = true;
        if (ImGui::MenuItem("Save screenshot (PNG)")) save_screenshot_file();
        ImGui::Separator();
        if (ImGui::MenuItem("Quit", "Q")) viewer_push_key(GLFW_KEY_Q, 0);
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("View")) {
        if (ImGui::MenuItem("Fit", "F")) viewer_push_key(GLFW_KEY_F, 0);
        if (ImGui::MenuItem("Zoom in", "wheel / =")) post_cmd(CMD_ZOOM, 2.0);
        if (ImGui::MenuItem("Zoom out", "wheel / -")) post_cmd(CMD_ZOOM, 0.5);
        if (ImGui::MenuItem("Go to...")) g_show_goto = true;
        ImGui::Separator();
        if (ImGui::MenuItem("Outlines", "O")) viewer_push_key(GLFW_KEY_O, 0);
        if (ImGui::MenuItem("Tree mode (R-tree MBRs)", "R")) viewer_push_key(GLFW_KEY_R, 0);
        if (ImGui::MenuItem("Tree depth -", "S")) viewer_push_key(GLFW_KEY_S, 0);
        if (ImGui::MenuItem("Tree depth +", "T")) viewer_push_key(GLFW_KEY_T, 0);
        ImGui::Separator();
        if (ImGui::MenuItem("Performance HUD", "G")) viewer_push_key(GLFW_KEY_G, 0);
        if (ImGui::MenuItem("Print performance report", "P")) viewer_push_key(GLFW_KEY_P, 0);
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Layers")) {
        if (ImGui::MenuItem("All on", "A")) post_cmd(CMD_ALL_LAYERS, 1);
        if (ImGui::MenuItem("All off")) post_cmd(CMD_ALL_LAYERS, 0);
        ImGui::Separator();
        std::vector<LayerInfo> ls;
        { std::lock_guard<std::mutex> lk(g_mu); ls = g_state.layers; }
        for (size_t i = 0; i < ls.size(); ++i) {
            ImVec4 c(ls[i].rgb[0], ls[i].rgb[1], ls[i].rgb[2], 1);
            ImGui::ColorButton(("##c" + std::to_string(i)).c_str(), c, ImGuiColorEditFlags_NoTooltip, ImVec2(12, 12));
            ImGui::SameLine();
            char lab[128];
            snprintf(lab, sizeof lab, "%2zu  %s", i + 1, ls[i].label.c_str());
            if (ImGui::MenuItem(lab, i < 10 ? std::to_string((i + 1) % 10).c_str() : nullptr, ls[i].visible))
                post_cmd(CMD_LAYER, (double)(i + 1), ls[i].visible ? 0 : 1);
        }
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Nets")) {
        int n_total = (int)oas_nets_count();
        int32_t cats[6] = {0, 0, 0, 0, 0, 0}; // [signal, clock, power, ground, special_other, critical]
        oas_nets_category_counts(cats);
        bool h_ck, h_pw, h_gd, h_sp, h_cr;
        bool sp, ck, pw, gd, sg, co;
        int nsel_cnt = 0;
        std::string s_pw, s_gd, s_ck;
        {
            std::lock_guard<std::mutex> lk(g_mu);
            h_ck = g_state.net_hl_clock; h_pw = g_state.net_hl_power; h_gd = g_state.net_hl_ground;
            h_sp = g_state.net_hl_special; h_cr = g_state.net_hl_critical;
            sp = g_state.net_show_special; ck = g_state.net_show_clock; pw = g_state.net_show_power;
            gd = g_state.net_show_ground; sg = g_state.net_show_signal; co = g_state.net_show_critical_only;
            nsel_cnt = g_state.net_selected_count;
            s_pw = g_state.sample_power; s_gd = g_state.sample_ground; s_ck = g_state.sample_clock;
        }
        const bool hide_sig = !sg;
        const bool any_filter = (nsel_cnt > 0) || hide_sig || !pw || !gd || !ck || !sp || co;
        char buf[160];
        snprintf(buf, sizeof buf, "Nets (%d)%s", n_total,
                 n_total <= 0 ? "  [no data-lake nets]" : "  [Hierarchy > Layer > Net]");
        ImGui::MenuItem(buf, nullptr, false, false);
        ImGui::Separator();

        snprintf(buf, sizeof buf, "Hide Signal Nets (%d)", (int)cats[0]);
        if (ImGui::MenuItem(buf, nullptr, hide_sig, n_total > 0 && cats[0] > 0))
            post_cmd(CMD_NET_FILTER, 0, hide_sig ? 1 : 0);

        ImGui::Separator();
        if (!s_pw.empty() && cats[2] == 1) snprintf(buf, sizeof buf, "Select Power (1: %s)", s_pw.c_str());
        else snprintf(buf, sizeof buf, "Select Power (%d)", (int)cats[2]);
        if (ImGui::MenuItem(buf, nullptr, h_pw, cats[2] > 0)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 2, h_pw ? 0 : 1);

        if (!s_gd.empty() && cats[3] == 1) snprintf(buf, sizeof buf, "Select Ground (1: %s)", s_gd.c_str());
        else snprintf(buf, sizeof buf, "Select Ground (%d)", (int)cats[3]);
        if (ImGui::MenuItem(buf, nullptr, h_gd, cats[3] > 0)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 3, h_gd ? 0 : 1);

        if (!s_ck.empty() && cats[1] == 1)
            snprintf(buf, sizeof buf, "Select Clock (1: %s)", s_ck.c_str());
        else if (!s_ck.empty() && cats[1] > 1)
            snprintf(buf, sizeof buf, "Select Clock (%d: %s, ...)", (int)cats[1], s_ck.c_str());
        else
            snprintf(buf, sizeof buf, "Select Clock (%d)", (int)cats[1]);
        if (ImGui::MenuItem(buf, nullptr, h_ck, cats[1] > 0)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 1, h_ck ? 0 : 1);

        if (cats[4] > 0) {
            snprintf(buf, sizeof buf, "Select Special (%d)", (int)cats[4]);
            if (ImGui::MenuItem(buf, nullptr, h_sp, true)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 4, h_sp ? 0 : 1);
        }
        snprintf(buf, sizeof buf, "Select Critical (%d)", (int)cats[5]);
        if (ImGui::MenuItem(buf, nullptr, h_cr, cats[5] > 0)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 5, h_cr ? 0 : 1);

        snprintf(buf, sizeof buf, "Clear Net Selection (%d selected)", nsel_cnt);
        if (ImGui::MenuItem(buf, nullptr, false, nsel_cnt > 0)) post_cmd(CMD_NET_HIGHLIGHT_CAT, 98, 0);

        if (ImGui::MenuItem("Show All Nets (Reset Filter)", nullptr, false, any_filter))
            post_cmd(CMD_NET_HIGHLIGHT_CAT, 99, 0);

        ImGui::Separator();
        if (ImGui::MenuItem("Net List & Search...", nullptr, g_show_nets, n_total > 0)) g_show_nets = !g_show_nets;
        if (ImGui::MenuItem("Run STA (MAGVIEWER_STA_CMD)", nullptr, false, n_total > 0)) post_cmd(CMD_NET_RUN_STA, 0, 0);
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Cell")) {
        if (ImGui::MenuItem("Print placement under the cursor", "I")) viewer_push_key(GLFW_KEY_I, 0);
        if (ImGui::MenuItem("Print cursor position", "/")) viewer_push_char('/');
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Assistant")) {
        for (size_t i = 0; i < g_eps.size(); ++i) {
            std::string lab = g_eps[i].name + "  (" + g_eps[i].model + ")";
            if (ImGui::MenuItem(lab.c_str(), nullptr, g_ep == (int)i)) g_ep = (int)i;
        }
        if (ImGui::MenuItem("Claude (MCP)", nullptr, g_ep == (int)g_eps.size())) g_ep = (int)g_eps.size();
        ImGui::Separator();
        if (ImGui::MenuItem("Show conversation", nullptr, g_show_log)) g_show_log = !g_show_log;
        if (ImGui::MenuItem("Send view context with prompts", nullptr, g_with_ctx)) g_with_ctx = !g_with_ctx;
        if (ImGui::MenuItem("Clear conversation")) {
            std::lock_guard<std::mutex> lk(g_mu);
            g_chat.clear();
            g_history = json::array();
        }
        ImGui::Separator();
        if (ImGui::MenuItem("Language models...")) g_show_settings = true;
        if (ImGui::MenuItem("Connect Claude Code...")) g_show_connect = true;
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Help")) {
        if (ImGui::MenuItem("Key map overlay", "H")) viewer_push_key(GLFW_KEY_H, 0);
        if (ImGui::MenuItem("Print key map", "?")) viewer_push_char('?');
        if (ImGui::MenuItem("About")) g_show_about = true;
        ImGui::EndMenu();
    }
    // right side: what the prompt bar talks to
    std::string tag = g_ep < (int)g_eps.size() ? "assistant: " + g_eps[g_ep].name : "assistant: Claude (MCP)";
    if (g_mcp_port) tag += "   mcp :" + std::to_string(g_mcp_port);
    float w = ImGui::CalcTextSize(tag.c_str()).x;
    ImGui::SameLine(ImGui::GetWindowWidth() - w - 12);
    ImGui::TextDisabled("%s", tag.c_str());
    g_canvas_top = (int)ImGui::GetFrameHeight();
    ImGui::EndMainMenuBar();
}

void draw_prompt_bar() {
    ImGuiIO& io = ImGui::GetIO();
    const float bar = ImGui::GetFrameHeight() + 2 * ImGui::GetStyle().WindowPadding.y;
    const float logh = g_show_log ? std::min(260.0f, io.DisplaySize.y * 0.35f) : 0.0f;
    const float h = bar + logh;
    ImGui::SetNextWindowPos(ImVec2(0, io.DisplaySize.y - h));
    ImGui::SetNextWindowSize(ImVec2(io.DisplaySize.x, h));
    ImGuiWindowFlags fl = ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
                          ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoSavedSettings |
                          ImGuiWindowFlags_NoBringToFrontOnFocus;
    ImGui::Begin("##prompt", nullptr, fl);
    if (g_show_log) {
        ImGui::BeginChild("##log", ImVec2(0, logh - ImGui::GetStyle().ItemSpacing.y), ImGuiChildFlags_Borders);
        {
            std::lock_guard<std::mutex> lk(g_mu);
            for (auto& l : g_chat) {
                ImVec4 c = l.who == WHO_USER ? ImVec4(0.65f, 0.85f, 1.0f, 1) : l.who == WHO_ASSISTANT ? ImVec4(0.95f, 0.95f, 0.85f, 1)
                         : l.who == WHO_ERROR ? ImVec4(1.0f, 0.45f, 0.4f, 1) : ImVec4(0.55f, 0.6f, 0.55f, 1);
                ImGui::PushStyleColor(ImGuiCol_Text, c);
                ImGui::TextWrapped("%s%s", l.who == WHO_USER ? "> " : "", l.text.c_str());
                ImGui::PopStyleColor();
            }
            if (g_busy) ImGui::TextDisabled("thinking...");
        }
        if (ImGui::GetScrollY() >= ImGui::GetScrollMaxY() - 4) ImGui::SetScrollHereY(1.0f);
        ImGui::EndChild();
    }
    // endpoint selector
    std::string cur = g_ep < (int)g_eps.size() ? g_eps[g_ep].name : "Claude (MCP)";
    ImGui::SetNextItemWidth(130);
    if (ImGui::BeginCombo("##ep", cur.c_str())) {
        for (size_t i = 0; i < g_eps.size(); ++i)
            if (ImGui::Selectable((g_eps[i].name + "  " + g_eps[i].model).c_str(), g_ep == (int)i)) g_ep = (int)i;
        if (ImGui::Selectable("Claude (MCP)", g_ep == (int)g_eps.size())) g_ep = (int)g_eps.size();
        ImGui::EndCombo();
    }
    ImGui::SameLine();
    float right = 200;
    ImGui::SetNextItemWidth(std::max(100.0f, ImGui::GetContentRegionAvail().x - right));
    if (g_focus_prompt) { ImGui::SetKeyboardFocusHere(); g_focus_prompt = false; }
    bool enter = ImGui::InputTextWithHint("##prompt_in", "Ask about this layout, or tell it what to show "
                                          "(e.g. \"show only metal 1 and zoom to the bottom left macro\")",
                                          g_prompt, sizeof g_prompt, ImGuiInputTextFlags_EnterReturnsTrue);
    if (enter) { send_prompt(); g_focus_prompt = true; }
    ImGui::SameLine();
    ImGui::BeginDisabled(g_busy && g_ep < (int)g_eps.size());
    if (ImGui::Button(g_busy ? "..." : "Send")) send_prompt();
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::Checkbox("context", &g_with_ctx);
    ImGui::SameLine();
    if (ImGui::Button(g_show_log ? "v" : "^")) g_show_log = !g_show_log;
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("show / hide the conversation");
    ImGui::End();
    g_canvas_bottom = (int)h;
}

} // namespace

// ================================================================== C API (magviewer.f90)
extern "C" {

// After the window exists, the context is current and viewer_input_install has run. Returns 1
// when the menus / prompt bar are on.
int viewer_ui_init(GLFWwindow* win) {
    g_win = win;
    g_core = viewer_gfx_is_core() != 0;
    g_exe_path = exe_path();
    curl_global_init(CURL_GLOBAL_DEFAULT);
    load_llm();
    start_mcp();
    const char* e = getenv("MAGVIEWER_UI");
    bool want = !(e && *e == '0');
#ifndef VIEWER_UI_HAVE_GL2
    if (want && !g_core) { fprintf(stderr, "MAGVIEWER: menus need the core renderer (no <GL/gl.h> for the legacy one)\n"); want = false; }
#endif
    if (const char* sp = getenv("MAGVIEWER_PROMPT")) g_script_prompt = sp;
    if (!want) return 0;
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;                    // no imgui.ini next to the layout
    ImGui::StyleColorsDark();
    ImGuiStyle& st = ImGui::GetStyle();
    st.WindowRounding = 4; st.FrameRounding = 3;
    ImGui_ImplGlfw_InitForOpenGL(win, true);     // chains the viewer's GLFW callbacks
    if (g_core) ImGui_ImplOpenGL3_Init("#version 330 core");
#ifdef VIEWER_UI_HAVE_GL2
    else ImGui_ImplOpenGL2_Init();
#endif
    g_ui = true;
    chat(WHO_INFO, "Assistant: type below. Language models: Assistant > Language models; Claude: Assistant > Connect Claude Code.");
    return 1;
}

void viewer_ui_shutdown(void) {
    g_mcp_stop = true;
    if (g_listen_fd >= 0) { shutdown(g_listen_fd, SHUT_RDWR); close(g_listen_fd); g_listen_fd = -1; }
    if (!g_ui) return;
    if (g_core) ImGui_ImplOpenGL3_Shutdown();
#ifdef VIEWER_UI_HAVE_GL2
    else ImGui_ImplOpenGL2_Shutdown();
#endif
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    g_ui = false;
}

// Window area left for the layout canvas (between menu bar and prompt bar), and the cursor in
// canvas coordinates (y from the top of the canvas).
void viewer_canvas_size(GLFWwindow* w, int* cw, int* ch) {
    int ww, wh;
    glfwGetWindowSize(w, &ww, &wh);
    *cw = ww;
    *ch = std::max(1, wh - g_canvas_top - g_canvas_bottom);
}
void viewer_cursor_pos(GLFWwindow* w, double* x, double* y) {
    glfwGetCursorPos(w, x, y);
    *y -= g_canvas_top;
}

// Build this frame's menus and prompt bar (before the layout is drawn).
void viewer_ui_new_frame(void) {
    if (!g_ui) { viewer_gl_set_canvas(0, 0); return; }
    if (g_core) ImGui_ImplOpenGL3_NewFrame();
#ifdef VIEWER_UI_HAVE_GL2
    else ImGui_ImplOpenGL2_NewFrame();
#endif
    ImGui_ImplGlfw_NewFrame();
    ImGui::NewFrame();
    if (!g_script_prompt.empty() && g_state.frame >= 1) {
        snprintf(g_prompt, sizeof g_prompt, "%s", g_script_prompt.c_str());
        g_script_prompt.clear();
        send_prompt();
    }
    draw_menus();
    draw_prompt_bar();
    draw_settings();
    draw_connect();
    draw_about();
    draw_open();
    draw_goto();
    draw_nets();
    ImGuiIO& io = ImGui::GetIO();
    viewer_gl_set_canvas(g_canvas_bottom, g_canvas_top);
    viewer_gl_set_capture(io.WantCaptureKeyboard || io.WantTextInput, io.WantCaptureMouse);
}

// After the layout is drawn: fulfil a screenshot request (canvas only), then draw the UI on top.
void viewer_ui_render(void) {
    bool want = false;
    { std::lock_guard<std::mutex> lk(g_mu); want = g_capture.requested && !g_capture.done; }
    if (want) {
        int ww, wh;
        glfwGetFramebufferSize(g_win, &ww, &wh);
        int h = std::max(1, wh - g_canvas_top - g_canvas_bottom);
        std::vector<unsigned char> rgb((size_t)ww * h * 3);
        viewer_read_pixels(rgb.data(), 0, g_canvas_bottom, ww, h);
        {
            std::lock_guard<std::mutex> lk(g_mu);
            g_capture.rgb.swap(rgb);
            g_capture.w = ww; g_capture.h = h;
            g_capture.done = true;
        }
        g_cv.notify_all();
    }
    if (!g_ui) return;
    ImGui::Render();
    if (g_core) ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
#ifdef VIEWER_UI_HAVE_GL2
    else ImGui_ImplOpenGL2_RenderDrawData(ImGui::GetDrawData());
#endif
}

int viewer_ui_active(void) { return g_ui ? 1 : 0; }

// ---- state from Fortran (strings are (pointer, length), not NUL-terminated)
void viewer_ui_set_info(const char* file, int nf, const char* cell, int nc, double x1, double y1, double x2, double y2,
                        long long total_boxes, double load_s) {
    std::lock_guard<std::mutex> lk(g_mu);
    g_state.file.assign(file, (size_t)std::max(0, nf));
    g_state.cell.assign(cell, (size_t)std::max(0, nc));
    g_state.design[0] = x1; g_state.design[1] = y1; g_state.design[2] = x2; g_state.design[3] = y2;
    g_state.total_boxes = total_boxes;
    g_state.load_s = load_s;
    g_state.renderer = viewer_gfx_is_core() ? "OpenGL 3.3 core" : "legacy OpenGL";
}
void viewer_ui_set_layer_count(int n) {
    std::lock_guard<std::mutex> lk(g_mu);
    g_state.layers.resize((size_t)std::max(0, n));
}
void viewer_ui_set_layer(int i, const char* label, int n, float r, float g, float b, int visible) {
    std::lock_guard<std::mutex> lk(g_mu);
    if (i < 1 || i > (int)g_state.layers.size()) return;
    LayerInfo& l = g_state.layers[(size_t)i - 1];
    l.label.assign(label, (size_t)std::max(0, n));
    l.rgb[0] = r; l.rgb[1] = g; l.rgb[2] = b;
    l.visible = visible != 0;
}
void viewer_ui_set_net_count(int n) {
    std::lock_guard<std::mutex> lk(g_mu);
    g_state.net_sel.assign((size_t)std::max(0, n), 0);
    g_state.net_selected_count = 0;
    g_state.net_hl_clock = g_state.net_hl_power = g_state.net_hl_ground = g_state.net_hl_special = g_state.net_hl_critical = false;
    ++g_state.net_sel_gen;
}
void viewer_ui_set_net(int i, const char* /*name*/, int /*nn*/, const char* /*use*/, int /*nu*/, int /*flags*/, int /*nconn*/, int selected) {
    std::lock_guard<std::mutex> lk(g_mu);
    if (i < 1 || i > (int)g_state.net_sel.size()) return;
    g_state.net_sel[(size_t)i - 1] = selected != 0 ? 1 : 0;
    ++g_state.net_sel_gen;
}
void viewer_ui_sync_net_sel(const int* sel, int n) {
    const size_t m = (size_t)std::max(0, n);
    int nsel_cnt = 0;
    bool h_ck = false, h_pw = false, h_gd = false, h_sp = false, h_cr = false;
    std::string s_pw, s_gd, s_ck;
    for (size_t i = 0; i < m; ++i) {
        const int fl = (int)oas_nets_flags((int32_t)i);
        const bool isPw = (fl & 4) != 0, isGd = (fl & 8) != 0, isCk = (fl & 2) != 0;
        const bool isSp = (fl & 1) != 0 && !isPw && !isGd && !isCk;
        const bool isCr = (fl & 16) != 0;
        if (isPw && s_pw.empty()) s_pw = oas_nets_name((int32_t)i);
        if (isGd && s_gd.empty()) s_gd = oas_nets_name((int32_t)i);
        if (isCk && (s_ck.empty() || strlen(oas_nets_name((int32_t)i)) < s_ck.size())) s_ck = oas_nets_name((int32_t)i);
        if (sel[i] != 0) {
            ++nsel_cnt;
            if (isPw) h_pw = true;
            if (isGd) h_gd = true;
            if (isCk) h_ck = true;
            if (isSp) h_sp = true;
            if (isCr) h_cr = true;
        }
    }
    std::lock_guard<std::mutex> lk(g_mu);
    g_state.net_sel.resize(m);
    for (size_t i = 0; i < m; ++i) g_state.net_sel[i] = sel[i] != 0 ? 1 : 0;
    g_state.net_selected_count = nsel_cnt;
    g_state.net_hl_clock = h_ck; g_state.net_hl_power = h_pw; g_state.net_hl_ground = h_gd;
    g_state.net_hl_special = h_sp; g_state.net_hl_critical = h_cr;
    g_state.sample_power = std::move(s_pw);
    g_state.sample_ground = std::move(s_gd);
    g_state.sample_clock = std::move(s_ck);
    ++g_state.net_sel_gen;
}
void viewer_ui_set_net_filters(int sp, int ck, int pw, int gd, int sg, int co, int crit_count) {
    std::lock_guard<std::mutex> lk(g_mu);
    g_state.net_show_special = sp!=0; g_state.net_show_clock = ck!=0; g_state.net_show_power = pw!=0;
    g_state.net_show_ground = gd!=0; g_state.net_show_signal = sg!=0; g_state.net_show_critical_only = co!=0;
    g_state.net_critical_count = crit_count;
    ++g_state.net_sel_gen;
}
// Called once per frame, last: also counts frames (commands wait for the frame after them).
void viewer_ui_set_view(double x1, double y1, double x2, double y2, double um_per_px, double cx, double cy, int in_view,
                        long long boxes, double frame_ms, const char* hover, int nh) {
    {
        std::lock_guard<std::mutex> lk(g_mu);
        g_state.view[0] = x1; g_state.view[1] = y1; g_state.view[2] = x2; g_state.view[3] = y2;
        g_state.um_per_px = um_per_px;
        g_state.cursor[0] = cx; g_state.cursor[1] = cy;
        g_state.in_view = in_view != 0;
        g_state.boxes = boxes;
        g_state.frame_ms = frame_ms;
        g_state.hover.assign(hover, (size_t)std::max(0, nh));
        g_state.frame++;
    }
    g_cv.notify_all();
}

// ---- commands for Fortran: returns the id (0: none); s receives a NUL-free string, length *ns
int viewer_ui_next_command(int* kind, double* a, char* s, int slen, int* ns) {
    std::lock_guard<std::mutex> lk(g_mu);
    if (g_cmds.empty()) return 0;
    auto c = g_cmds.front();
    g_cmds.pop_front();
    *kind = c->kind;
    for (int i = 0; i < 4; ++i) a[i] = c->a[i];
    int n = (int)std::min(c->s.size(), (size_t)std::max(0, slen));
    memcpy(s, c->s.data(), (size_t)n);
    *ns = n;
    c->taken = true;
    g_taken[c->id] = c;
    return c->id;
}
void viewer_ui_command_done(int id, const char* text, int n) {
    {
        std::lock_guard<std::mutex> lk(g_mu);
        auto it = g_taken.find(id);
        if (it == g_taken.end()) return;
        it->second->result.assign(text, (size_t)std::max(0, n));
        it->second->done = true;
        it->second->done_frame = g_state.frame;
        g_taken.erase(it);
    }
    g_cv.notify_all();
}
// 1 while a command, a model answer or an MCP wait is pending (the main loop should not sleep long)
int viewer_ui_busy(void) {
    std::lock_guard<std::mutex> lk(g_mu);
    return (!g_cmds.empty() || g_busy || (g_capture.requested && !g_capture.done)) ? 1 : 0;
}

} // extern "C"
