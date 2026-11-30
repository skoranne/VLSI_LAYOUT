/* viewer_gl.c: small C helpers for MAGVIEWER (Fortran keeps the application logic).
 *
 *  - Input: GLFW key / character / scroll / mouse-button callbacks push events into a ring
 *    buffer that Fortran drains once per frame (viewer_input_next). This avoids Fortran
 *    procedure-pointer callbacks and makes edge-triggered keys reliable ('?', '1'..'0', ...).
 *  - Text: 8x13 bitmap glyphs (legacy path) drawn via glBitmap when available; in core profile
 *    this path is limited. Screenshot uses glReadPixels.
 */
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION
#include <OpenGL/gl3.h>
#else
/* Minimal GL types/constants for legacy path; core path prefers gl3.h if available */
typedef unsigned int GLenum;
typedef int GLint;
typedef int GLsizei;
typedef unsigned int GLuint;
typedef float GLfloat;
typedef unsigned char GLubyte;
typedef char GLchar;
extern void glRasterPos2f(GLfloat x, GLfloat y);
extern void glBitmap(GLsizei w, GLsizei h, GLfloat xo, GLfloat yo, GLfloat xm, GLfloat ym, const GLubyte* b);
extern void glPixelStorei(GLenum p, GLint v);
extern void glReadPixels(GLint x, GLint y, GLsizei w, GLsizei h, GLenum f, GLenum t, void* d);
extern void glReadBuffer(GLenum m);
extern void glFinish(void);
extern void glWindowPos2i(GLint x, GLint y);
extern void glDrawPixels(GLsizei w, GLsizei h, GLenum f, GLenum t, const void* d);
#define GL_UNPACK_ALIGNMENT 0x0CF5
#define GL_PACK_ALIGNMENT 0x0D05
#define GL_RGB 0x1907
#define GL_UNSIGNED_BYTE 0x1401
#define GL_BACK 0x0405
#endif

/* ---------------- input queue ---------------- */
typedef struct { int type, code, mods, action; double x, y; } ViewerEvent;
#define QN 4096
static ViewerEvent q[QN];
static int qhead = 0, qtail = 0;

static void push(int type, int code, int mods, int action, double x, double y) {
    int nt = (qtail + 1) % QN;
    if (nt == qhead) return;                       /* full: drop */
    q[qtail].type = type; q[qtail].code = code; q[qtail].mods = mods;
    q[qtail].action = action; q[qtail].x = x; q[qtail].y = y;
    qtail = nt;
}
static void key_cb(GLFWwindow* w, int key, int sc, int action, int mods) {
    (void)w; (void)sc;
    if (action == GLFW_RELEASE) return;
    push(1, key, mods, action, 0, 0);
}
static void char_cb(GLFWwindow* w, unsigned int cp) { (void)w; push(2, (int)cp, 0, 1, 0, 0); }
static void scroll_cb(GLFWwindow* w, double dx, double dy) {
    double cx, cy; glfwGetCursorPos(w, &cx, &cy);
    push(3, dy > 0 ? 1 : (dy < 0 ? -1 : 0), 0, 1, cx, cy);
    (void)dx;
}
static void mouse_cb(GLFWwindow* w, int button, int action, int mods) {
    double cx, cy; glfwGetCursorPos(w, &cx, &cy);
    push(4, button, mods, action, cx, cy);
}

/* event types: 1 key (code = GLFW key, action 1 press / 2 repeat), 2 character (code = Unicode),
   3 scroll (code = +1/-1, x/y = cursor), 4 mouse button (action 1 press / 0 release, x/y = cursor) */
void viewer_input_install(GLFWwindow* w) {
    glfwSetKeyCallback(w, key_cb);
    glfwSetCharCallback(w, char_cb);
    glfwSetScrollCallback(w, scroll_cb);
    glfwSetMouseButtonCallback(w, mouse_cb);
}
int viewer_input_next(int* type, int* code, int* mods, int* action, double* x, double* y) {
    if (qhead == qtail) return 0;
    ViewerEvent* e = &q[qhead];
    *type = e->type; *code = e->code; *mods = e->mods; *action = e->action; *x = e->x; *y = e->y;
    qhead = (qhead + 1) % QN;
    return 1;
}
static void err_cb(int code, const char* desc) { fprintf(stderr, "GLFW error %d: %s\n", code, desc); }
void viewer_glfw_errors(void) { glfwSetErrorCallback(err_cb); }
/* Before window creation: on macOS request a 3.3 core context (forward-compatible). On Linux,
   MAGVIEWER_EGL=1 creates the context through EGL instead of GLX (Mesa/software or NVIDIA EGL). */
void viewer_context_hints(void) {
#ifdef __APPLE__
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
#else
    const char* e = getenv("MAGVIEWER_EGL");
    if (e && *e && *e != '0') glfwWindowHint(GLFW_CONTEXT_CREATION_API, GLFW_EGL_CONTEXT_API);
#endif
}
/* Inject key presses from a test script: space-separated tokens. A single letter or digit is
   a key press (its GLFW key code is the upper-case ASCII); '?' and '/' are characters;
   PgUp / PgDn / Esc are keys; "S-x" adds Shift. Returns the number of events queued. */
int viewer_input_script(const char* s, int n) {
    int k = 0, i = 0;
    while (i < n) {
        while (i < n && s[i] == ' ') ++i;
        int j = i;
        while (j < n && s[j] != ' ') ++j;
        if (j > i) {
            const char* t = s + i; int len = j - i, mods = 0;
            if (len > 2 && t[0] == 'S' && t[1] == '-') { mods = GLFW_MOD_SHIFT; t += 2; len -= 2; }
            if (len == 1) {
                char c = t[0];
                if (c == '?' || c == '/') push(2, c, 0, 1, 0, 0);
                else {
                    if (c >= 'a' && c <= 'z') c = (char)(c - 32);
                    push(1, c, mods, 1, 0, 0);
                }
                ++k;
            } else if (len == 4 && t[0] == 'P' && t[2] == 'U') { push(1, GLFW_KEY_PAGE_UP, mods, 1, 0, 0); ++k; }
            else if (len == 4 && t[0] == 'P' && t[2] == 'D') { push(1, GLFW_KEY_PAGE_DOWN, mods, 1, 0, 0); ++k; }
            else if (len == 3 && t[0] == 'E') { push(1, GLFW_KEY_ESCAPE, mods, 1, 0, 0); ++k; }
        }
        i = j;
    }
    return k;
}
void viewer_swap_interval(int n) { glfwSwapInterval(n); }
double viewer_time(void) { return glfwGetTime(); }

/* ---------------- text ---------------- */
static const signed char* font_bits = NULL;     /* 13 rows x 95 glyphs, bottom row first */
void viewer_text_set_font(const signed char* bits) { font_bits = bits; }

/* Draw s[0..n) - no-op in Apple core path (bitmap text not supported) */
void viewer_draw_text(float x, float y, const char* s, int n) {
#ifdef __APPLE__
    (void)x; (void)y; (void)s; (void)n;
    return;
#else
    if (!font_bits || n <= 0) return;
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glRasterPos2f(x, y);
    for (int i = 0; i < n; ++i) {
        int c = (unsigned char)s[i];
        if (c < 32 || c > 126) c = '?';
        glBitmap(8, 13, 0.0f, 0.0f, 8.0f, 0.0f, (const GLubyte*)(font_bits + (c - 32) * 13));
    }
#endif
}

/* ---------------- screenshot ---------------- */
int viewer_screenshot_ppm(const char* path, int w, int h) {
    if (w <= 0 || h <= 0) return 1;
    unsigned char* px = (unsigned char*)malloc((size_t)w * h * 3);
    if (!px) return 1;
    glFinish();
    glReadBuffer(GL_BACK);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, px);
    FILE* f = fopen(path, "wb");
    if (!f) { free(px); return 1; }
    fprintf(f, "P6\n%d %d\n255\n", w, h);
    for (int r = h - 1; r >= 0; --r) fwrite(px + (size_t)r * w * 3, 1, (size_t)w * 3, f);
    fclose(f);
    free(px);
    return 0;
}
void viewer_finish(void) { glFinish(); }

/* Draw a w x h RGB image (rows bottom to top) with its lower-left pixel at window pixel (x, y). */
void viewer_draw_rgb(int x, int y, int w, int h, const unsigned char* rgb) {
    if (w <= 0 || h <= 0 || !rgb) return;
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glWindowPos2i(x, y);
    glDrawPixels(w, h, GL_RGB, GL_UNSIGNED_BYTE, rgb);
}

/* ===================== OpenGL 3.3 core helpers (macOS) ===================== */
#ifdef __APPLE__
static GLuint g_prog = 0;
static GLuint g_vao = 0;
static GLuint g_vbo = 0;
static GLint  g_uMVP = -1;
static GLint  g_uColor = -1;
static int   g_core_ready = 0;

static GLuint compile_shader(GLenum type, const char* src) {
    GLuint sh = glCreateShader(type);
    glShaderSource(sh, 1, &src, NULL);
    glCompileShader(sh);
    GLint ok = 0;
    glGetShaderiv(sh, GL_COMPILE_STATUS, &ok);
    if (!ok) {
        char log[1024];
        glGetShaderInfoLog(sh, sizeof(log), NULL, log);
        fprintf(stderr, "GL shader compile error: %s\n", log);
    }
    return sh;
}

static void viewer_core_init_gl(void) {
    if (g_core_ready) return;
    const char* vs_src =
        "#version 330 core\n"
        "layout(location=0) in ivec2 aPos;\n"
        "uniform mat4 uMVP;\n"
        "void main(){ gl_Position = uMVP * vec4(float(aPos.x), float(aPos.y), 0.0, 1.0); }\n";
    const char* fs_src =
        "#version 330 core\n"
        "uniform vec4 uColor;\n"
        "out vec4 FragColor;\n"
        "void main(){ FragColor = uColor; }\n";
    GLuint vs = compile_shader(GL_VERTEX_SHADER, vs_src);
    GLuint fs = compile_shader(GL_FRAGMENT_SHADER, fs_src);
    g_prog = glCreateProgram();
    glAttachShader(g_prog, vs);
    glAttachShader(g_prog, fs);
    glLinkProgram(g_prog);
    GLint ok = 0;
    glGetProgramiv(g_prog, GL_LINK_STATUS, &ok);
    if (!ok) {
        char log[1024];
        glGetProgramInfoLog(g_prog, sizeof(log), NULL, log);
        fprintf(stderr, "GL program link error: %s\n", log);
    }
    glDeleteShader(vs);
    glDeleteShader(fs);
    g_uMVP = glGetUniformLocation(g_prog, "uMVP");
    g_uColor = glGetUniformLocation(g_prog, "uColor");

    glGenVertexArrays(1, &g_vao);
    glGenBuffers(1, &g_vbo);
    glBindVertexArray(g_vao);
    glBindBuffer(GL_ARRAY_BUFFER, g_vbo);
    glEnableVertexAttribArray(0);
    /* Use integer attrib pointer for ivec2 */
    glVertexAttribIPointer(0, 2, GL_INT, 0, (void*)0);
    glBindVertexArray(0);
    g_core_ready = 1;
}

static void ortho_mat4(float l, float r, float b, float t, float out[16]) {
    memset(out, 0, 16*sizeof(float));
    out[0]  = 2.0f/(r-l);
    out[5]  = 2.0f/(t-b);
    out[10] = -1.0f;
    out[12] = -(r+l)/(r-l);
    out[13] = -(t+b)/(t-b);
    out[15] = 1.0f;
}

void viewer_core_set_ortho(float left, float right, float bottom, float top) {
    viewer_core_init_gl();
    float m[16];
    ortho_mat4(left, right, bottom, top, m);
    glUseProgram(g_prog);
    glUniformMatrix4fv(g_uMVP, 1, GL_FALSE, m);
}

void viewer_core_clear(float r, float g, float b, float a) {
    glClearColor(r,g,b,a);
    glClear(GL_COLOR_BUFFER_BIT);
}

void viewer_core_set_viewport(int x, int y, int w, int h) {
    glViewport(x,y,w,h);
}

void viewer_core_draw_quads_int(const int* verts, int count_quads, float cr, float cg, float cb, float ca, int outline) {
    if (!verts || count_quads <= 0) return;
    viewer_core_init_gl();
    glUseProgram(g_prog);
    glUniform4f(g_uColor, cr, cg, cb, ca);
    glBindVertexArray(g_vao);
    glBindBuffer(GL_ARRAY_BUFFER, g_vbo);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(count_quads * 4 * 2 * sizeof(int)), verts, GL_STREAM_DRAW);
    if (outline) {
        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
        glDrawArrays(GL_QUADS, 0, count_quads * 4);
        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
    } else {
        glDrawArrays(GL_QUADS, 0, count_quads * 4);
    }
    glBindVertexArray(0);
}

void viewer_core_fill_rect(float x1, float y1, float x2, float y2) {
    int verts[8] = { (int)x1, (int)y1, (int)x2, (int)y1, (int)x2, (int)y2, (int)x1, (int)y2 };
    if (g_core_ready == 0) viewer_core_init_gl();
    glUseProgram(g_prog);
    glBindVertexArray(g_vao);
    glBindBuffer(GL_ARRAY_BUFFER, g_vbo);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(4 * 2 * sizeof(int)), verts, GL_STREAM_DRAW);
    glDrawArrays(GL_QUADS, 0, 4);
    glBindVertexArray(0);
}
#endif /* __APPLE__ */

#ifndef __APPLE__
void viewer_core_set_ortho(float left, float right, float bottom, float top) { (void)left;(void)right;(void)bottom;(void)top; }
void viewer_core_clear(float r, float g, float b, float a) { (void)r;(void)g;(void)b;(void)a; }
void viewer_core_set_viewport(int x, int y, int w, int h) { (void)x;(void)y;(void)w;(void)h; }
void viewer_core_draw_quads_int(const int* verts, int count_quads, float cr, float cg, float cb, float ca, int outline) { (void)verts;(void)count_quads;(void)cr;(void)cg;(void)cb;(void)ca;(void)outline; }
void viewer_core_fill_rect(float x1, float y1, float x2, float y2) { (void)x1;(void)y1;(void)x2;(void)y2; }
void viewer_core_set_color(float r, float g, float b, float a) { (void)r;(void)g;(void)b;(void)a; }
#endif

#ifdef __APPLE__
void viewer_core_set_color(float r, float g, float b, float a) {
    viewer_core_init_gl();
    glUseProgram(g_prog);
    glUniform4f(g_uColor, r, g, b, a);
}
#endif
#ifndef __APPLE__
void viewer_core_set_color(float r, float g, float b, float a) { (void)r;(void)g;(void)b;(void)a; }
#endif

#ifdef __APPLE__
void viewer_core_draw_triangles_int(const int* verts, int count_tris, float cr, float cg, float cb, float ca) {
    if (!verts || count_tris <= 0) return;
    viewer_core_init_gl();
    glUseProgram(g_prog);
    glUniform4f(g_uColor, cr, cg, cb, ca);
    glBindVertexArray(g_vao);
    glBindBuffer(GL_ARRAY_BUFFER, g_vbo);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(count_tris * 3 * 2 * sizeof(int)), verts, GL_STREAM_DRAW);
    glDrawArrays(GL_TRIANGLES, 0, count_tris * 3);
    glBindVertexArray(0);
}
void viewer_core_draw_line_loop_int(const int* verts, int count_verts, float cr, float cg, float cb, float ca, float linew) {
    if (!verts || count_verts <= 0) return;
    viewer_core_init_gl();
    glUseProgram(g_prog);
    glUniform4f(g_uColor, cr, cg, cb, ca);
    glBindVertexArray(g_vao);
    glBindBuffer(GL_ARRAY_BUFFER, g_vbo);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(count_verts * 2 * sizeof(int)), verts, GL_STREAM_DRAW);
    glLineWidth(linew);
    glDrawArrays(GL_LINE_LOOP, 0, count_verts);
    glLineWidth(1.0f);
    glBindVertexArray(0);
}
#endif

#ifndef __APPLE__
void viewer_core_draw_triangles_int(const int* verts, int count_tris, float cr, float cg, float cb, float ca) { (void)verts;(void)count_tris;(void)cr;(void)cg;(void)cb;(void)ca; }
void viewer_core_draw_line_loop_int(const int* verts, int count_verts, float cr, float cg, float cb, float ca, float linew) { (void)verts;(void)count_verts;(void)cr;(void)cg;(void)cb;(void)ca;(void)linew; }
#endif
