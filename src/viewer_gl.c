/* viewer_gl.c - small C helpers for MAGVIEWER (magviewer.f90).
 *  - Input: GLFW key / character / scroll / mouse-button callbacks push events into a ring
 *    buffer that Fortran drains once per frame (viewer_input_next). This avoids Fortran
 *    procedure-pointer callbacks and makes edge-triggered keys reliable ('?', '1'..'0', ...).
 *  - Window: viewer_create_window makes the GLFW window and picks the renderer.
 *    MAGVIEWER_GL=auto (default) | core | legacy.
 *      core:   OpenGL 3.3 core profile. Boxes are drawn instanced from the layer arrays as they
 *              are (8 ints per box, corners x1,y1 x2,y1 x2,y2 x1,y2) and kept in one GPU buffer
 *              per layer until the layer's contents change. The shader subtracts an integer
 *              origin near the view centre before converting to float, so large DBU coordinates
 *              keep their precision. Text uses a glyph texture from the 8x13 font, images a
 *              texture. macOS always uses it (the only profile above 2.1 there); on Linux the
 *              3.3 entry points are loaded through glfwGetProcAddress (no GL headers needed).
 *      legacy: fixed-function GL (glBegin, client vertex arrays, glBitmap, glDrawPixels) for
 *              servers without a 3.3 context, e.g. indirect GLX over ssh -X. Linux only; auto
 *              falls back to it when a core context cannot be created or loaded.
 *    MAGVIEWER_EGL=1 (Linux) creates the context through EGL instead of GLX.
 *  - Screenshot: glReadPixels of the back buffer to a binary PPM.
 */
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>

#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION
#include <OpenGL/gl3.h>
#define HAVE_LEGACY 0
#else
#define HAVE_LEGACY 1
typedef unsigned int GLenum;
typedef unsigned int GLbitfield;
typedef unsigned int GLuint;
typedef int GLint;
typedef int GLsizei;
typedef unsigned char GLboolean;
typedef float GLfloat;
typedef double GLdouble;
typedef unsigned char GLubyte;
typedef char GLchar;
typedef ptrdiff_t GLsizeiptr;
/* OpenGL 1.1: exported by every libGL */
extern void glPixelStorei(GLenum p, GLint v);
extern void glReadBuffer(GLenum m);
extern void glReadPixels(GLint x, GLint y, GLsizei w, GLsizei h, GLenum f, GLenum t, void* d);
extern void glFinish(void);
extern void glViewport(GLint x, GLint y, GLsizei w, GLsizei h);
extern void glClearColor(GLfloat r, GLfloat g, GLfloat b, GLfloat a);
extern void glClear(GLbitfield m);
extern void glEnable(GLenum c);
extern void glDisable(GLenum c);
extern void glBlendFunc(GLenum s, GLenum d);
extern void glDrawArrays(GLenum mode, GLint first, GLsizei count);
extern void glGetIntegerv(GLenum p, GLint* v);
extern const GLubyte* glGetString(GLenum n);
extern void glGenTextures(GLsizei n, GLuint* t);
extern void glBindTexture(GLenum target, GLuint t);
extern void glTexImage2D(GLenum target, GLint level, GLint ifmt, GLsizei w, GLsizei h, GLint border,
                         GLenum fmt, GLenum type, const void* data);
extern void glTexParameteri(GLenum target, GLenum p, GLint v);
extern void glLineWidth(GLfloat w);
extern void glStencilFunc(GLenum f, GLint ref, GLuint mask);
extern void glStencilOp(GLenum sfail, GLenum zfail, GLenum pass);
extern void glStencilMask(GLuint mask);
extern void glClearStencil(GLint s);
extern void glColorMask(GLboolean r, GLboolean g, GLboolean b, GLboolean a);
extern void glCullFace(GLenum f);
/* fixed-function (legacy back end) */
extern void glRasterPos2f(GLfloat x, GLfloat y);
extern void glBitmap(GLsizei w, GLsizei h, GLfloat xo, GLfloat yo, GLfloat xm, GLfloat ym, const GLubyte* b);
extern void glWindowPos2i(GLint x, GLint y);
extern void glDrawPixels(GLsizei w, GLsizei h, GLenum f, GLenum t, const void* d);
extern void glMatrixMode(GLenum m);
extern void glLoadIdentity(void);
extern void glOrtho(GLdouble l, GLdouble r, GLdouble b, GLdouble t, GLdouble n, GLdouble f);
extern void glColor4f(GLfloat r, GLfloat g, GLfloat b, GLfloat a);
extern void glBegin(GLenum m);
extern void glEnd(void);
extern void glVertex2d(GLdouble x, GLdouble y);
extern void glEnableClientState(GLenum a);
extern void glDisableClientState(GLenum a);
extern void glVertexPointer(GLint size, GLenum type, GLsizei stride, const void* p);
extern void glPolygonMode(GLenum face, GLenum mode);
/* OpenGL 1.3 - 3.3 entry points of the core back end, loaded at run time */
#define VIEWER_GL_FUNCS(X) \
    X(GLuint, glCreateShader, (GLenum t)) \
    X(void, glShaderSource, (GLuint s, GLsizei n, const GLchar* const* src, const GLint* len)) \
    X(void, glCompileShader, (GLuint s)) \
    X(void, glGetShaderiv, (GLuint s, GLenum p, GLint* v)) \
    X(void, glGetShaderInfoLog, (GLuint s, GLsizei n, GLsizei* len, GLchar* log)) \
    X(GLuint, glCreateProgram, (void)) \
    X(void, glAttachShader, (GLuint p, GLuint s)) \
    X(void, glLinkProgram, (GLuint p)) \
    X(void, glGetProgramiv, (GLuint p, GLenum q, GLint* v)) \
    X(void, glGetProgramInfoLog, (GLuint p, GLsizei n, GLsizei* len, GLchar* log)) \
    X(void, glDeleteShader, (GLuint s)) \
    X(GLint, glGetUniformLocation, (GLuint p, const GLchar* name)) \
    X(void, glUseProgram, (GLuint p)) \
    X(void, glUniform1i, (GLint l, GLint v)) \
    X(void, glUniform2i, (GLint l, GLint a, GLint b)) \
    X(void, glUniform2f, (GLint l, GLfloat a, GLfloat b)) \
    X(void, glUniform4fv, (GLint l, GLsizei n, const GLfloat* v)) \
    X(void, glGenVertexArrays, (GLsizei n, GLuint* a)) \
    X(void, glBindVertexArray, (GLuint a)) \
    X(void, glGenBuffers, (GLsizei n, GLuint* b)) \
    X(void, glDeleteBuffers, (GLsizei n, const GLuint* b)) \
    X(void, glBindBuffer, (GLenum t, GLuint b)) \
    X(void, glBufferData, (GLenum t, GLsizeiptr n, const void* d, GLenum u)) \
    X(void, glEnableVertexAttribArray, (GLuint i)) \
    X(void, glVertexAttribPointer, (GLuint i, GLint n, GLenum t, GLboolean norm, GLsizei stride, const void* p)) \
    X(void, glVertexAttribIPointer, (GLuint i, GLint n, GLenum t, GLsizei stride, const void* p)) \
    X(void, glVertexAttribDivisor, (GLuint i, GLuint d)) \
    X(void, glDrawArraysInstanced, (GLenum m, GLint first, GLsizei n, GLsizei inst)) \
    X(void, glActiveTexture, (GLenum t))
#define DECLARE_PTR(ret, name, args) typedef ret (*PFN_##name) args; static PFN_##name p_##name = NULL;
VIEWER_GL_FUNCS(DECLARE_PTR)
#undef DECLARE_PTR
#define glCreateShader p_glCreateShader
#define glShaderSource p_glShaderSource
#define glCompileShader p_glCompileShader
#define glGetShaderiv p_glGetShaderiv
#define glGetShaderInfoLog p_glGetShaderInfoLog
#define glCreateProgram p_glCreateProgram
#define glAttachShader p_glAttachShader
#define glLinkProgram p_glLinkProgram
#define glGetProgramiv p_glGetProgramiv
#define glGetProgramInfoLog p_glGetProgramInfoLog
#define glDeleteShader p_glDeleteShader
#define glGetUniformLocation p_glGetUniformLocation
#define glUseProgram p_glUseProgram
#define glUniform1i p_glUniform1i
#define glUniform2i p_glUniform2i
#define glUniform2f p_glUniform2f
#define glUniform4fv p_glUniform4fv
#define glGenVertexArrays p_glGenVertexArrays
#define glBindVertexArray p_glBindVertexArray
#define glGenBuffers p_glGenBuffers
#define glDeleteBuffers p_glDeleteBuffers
#define glBindBuffer p_glBindBuffer
#define glBufferData p_glBufferData
#define glEnableVertexAttribArray p_glEnableVertexAttribArray
#define glVertexAttribPointer p_glVertexAttribPointer
#define glVertexAttribIPointer p_glVertexAttribIPointer
#define glVertexAttribDivisor p_glVertexAttribDivisor
#define glDrawArraysInstanced p_glDrawArraysInstanced
#define glActiveTexture p_glActiveTexture
/* Load the 3.3 entry points of the current context; 0 when one is missing. */
static int load_core_functions(void) {
    int ok = 1;
#define LOAD_PTR(ret, name, args) \
    p_##name = (PFN_##name)glfwGetProcAddress(#name); \
    if (!p_##name) { fprintf(stderr, "MAGVIEWER: GL entry point %s missing\n", #name); ok = 0; }
    VIEWER_GL_FUNCS(LOAD_PTR)
#undef LOAD_PTR
    return ok;
}
#define GL_FALSE 0
#define GL_UNPACK_ALIGNMENT 0x0CF5
#define GL_PACK_ALIGNMENT 0x0D05
#define GL_RGB 0x1907
#define GL_RED 0x1903
#define GL_R8 0x8229
#define GL_RGB8 0x8051
#define GL_UNSIGNED_BYTE 0x1401
#define GL_INT 0x1404
#define GL_FLOAT 0x1406
#define GL_BACK 0x0405
#define GL_FRONT 0x0404
#define GL_STENCIL_BUFFER_BIT 0x00000400
#define GL_STENCIL_TEST 0x0B90
#define GL_CULL_FACE 0x0B44
#define GL_ALWAYS 0x0207
#define GL_NOTEQUAL 0x0205
#define GL_KEEP 0x1E00
#define GL_INCR_WRAP 0x8507
#define GL_DECR_WRAP 0x8508
#define GL_LINES 0x0001
#define GL_COLOR_BUFFER_BIT 0x00004000
#define GL_DEPTH_TEST 0x0B71
#define GL_BLEND 0x0BE2
#define GL_SRC_ALPHA 0x0302
#define GL_ONE_MINUS_SRC_ALPHA 0x0303
#define GL_VIEWPORT 0x0BA2
#define GL_RENDERER 0x1F01
#define GL_VERSION 0x1F02
#define GL_LINE_LOOP 0x0002
#define GL_TRIANGLES 0x0004
#define GL_TRIANGLE_STRIP 0x0005
#define GL_QUADS 0x0007
#define GL_PROJECTION 0x1701
#define GL_MODELVIEW 0x1700
#define GL_VERTEX_ARRAY 0x8074
#define GL_FRONT_AND_BACK 0x0408
#define GL_LINE 0x1B01
#define GL_FILL 0x1B02
#define GL_VERTEX_SHADER 0x8B31
#define GL_FRAGMENT_SHADER 0x8B30
#define GL_COMPILE_STATUS 0x8B81
#define GL_LINK_STATUS 0x8B82
#define GL_ARRAY_BUFFER 0x8892
#define GL_STREAM_DRAW 0x88E0
#define GL_STATIC_DRAW 0x88E4
#define GL_TEXTURE_2D 0x0DE1
#define GL_TEXTURE0 0x84C0
#define GL_TEXTURE_MIN_FILTER 0x2801
#define GL_TEXTURE_MAG_FILTER 0x2800
#define GL_TEXTURE_WRAP_S 0x2802
#define GL_TEXTURE_WRAP_T 0x2803
#define GL_NEAREST 0x2600
#define GL_CLAMP_TO_EDGE 0x812F
#endif

/* ---------------- input queue ---------------- */
typedef struct { int type, code, mods, action; double x, y; } ViewerEvent;
#define QN 4096
static ViewerEvent q[QN];
static int qhead = 0, qtail = 0;

/* Menu bar / prompt bar (viewer_ui.cpp): the layout canvas is the window minus canvas_top pixels
   at the top and canvas_bottom at the bottom; events the UI takes (typing in the prompt, clicks on
   the menus) do not reach the viewer. */
static int canvas_bottom = 0, canvas_top = 0, capture_kbd = 0, capture_mouse = 0;
void viewer_gl_set_canvas(int bottom, int top) { canvas_bottom = bottom; canvas_top = top; }
void viewer_gl_set_capture(int kbd, int mouse) { capture_kbd = kbd; capture_mouse = mouse; }
int viewer_ui_kbd_captured(void) { return capture_kbd; }

static void push(int type, int code, int mods, int action, double x, double y) {
    int nt = (qtail + 1) % QN;
    if (nt == qhead) return;                       /* full: drop */
    q[qtail].type = type; q[qtail].code = code; q[qtail].mods = mods;
    q[qtail].action = action; q[qtail].x = x; q[qtail].y = y;
    qtail = nt;
}
static void key_cb(GLFWwindow* w, int key, int sc, int action, int mods) {
    (void)w; (void)sc;
    if (action == GLFW_RELEASE || capture_kbd) return;
    push(1, key, mods, action, 0, 0);
}
static void char_cb(GLFWwindow* w, unsigned int cp) {
    (void)w;
    if (!capture_kbd) push(2, (int)cp, 0, 1, 0, 0);
}
/* cursor positions are pushed in canvas coordinates (y from the top of the canvas) */
static void scroll_cb(GLFWwindow* w, double dx, double dy) {
    double cx, cy; glfwGetCursorPos(w, &cx, &cy);
    if (capture_mouse) return;
    push(3, dy > 0 ? 1 : (dy < 0 ? -1 : 0), 0, 1, cx, cy - canvas_top);
    (void)dx;
}
static void mouse_cb(GLFWwindow* w, int button, int action, int mods) {
    double cx, cy; glfwGetCursorPos(w, &cx, &cy);
    if (capture_mouse && action == GLFW_PRESS) return;
    push(4, button, mods, action, cx, cy - canvas_top);
}
/* menu items that have a key */
void viewer_push_key(int code, int mods) { push(1, code, mods, 1, 0, 0); glfwPostEmptyEvent(); }
void viewer_push_char(int c) { push(2, c, 0, 1, 0, 0); glfwPostEmptyEvent(); }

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

/* ---------------- window and renderer choice ---------------- */
static int use_core = 1;           /* 1: core back end, 0: legacy */

static void base_hints(void) {
    glfwDefaultWindowHints();
    glfwWindowHint(GLFW_STENCIL_BITS, 8);          /* viewer_gfx_fill_winding */
#ifdef __APPLE__
    /* the viewer works in window pixels throughout: no 2x framebuffer on Retina displays */
    glfwWindowHint(GLFW_COCOA_RETINA_FRAMEBUFFER, GLFW_FALSE);
#else
    const char* e = getenv("MAGVIEWER_EGL");
    if (e && *e && *e != '0') glfwWindowHint(GLFW_CONTEXT_CREATION_API, GLFW_EGL_CONTEXT_API);
#endif
}
static void core_hints(void) {
    base_hints();
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
}

/* Create the window, make its context current and choose the back end (see the header).
   Returns NULL when no window could be made. */
GLFWwindow* viewer_create_window(int w, int h, const char* title) {
    const char* m = getenv("MAGVIEWER_GL");
    int want_legacy = m && strcmp(m, "legacy") == 0;
    int want_core = m && strcmp(m, "core") == 0;
    GLFWwindow* win = NULL;
#ifdef __APPLE__
    if (want_legacy) fprintf(stderr, "MAGVIEWER: MAGVIEWER_GL=legacy is not available on macOS; using core\n");
    (void)want_core;
    core_hints();
    win = glfwCreateWindow(w, h, title, NULL, NULL);
    if (!win) return NULL;
    glfwMakeContextCurrent(win);
    use_core = 1;
#else
    if (!want_legacy) {
        core_hints();
        win = glfwCreateWindow(w, h, title, NULL, NULL);
        if (win) {
            glfwMakeContextCurrent(win);
            if (!load_core_functions()) {
                glfwMakeContextCurrent(NULL);
                glfwDestroyWindow(win);
                win = NULL;
            }
        }
        if (!win && want_core) return NULL;
        if (!win) fprintf(stderr, "MAGVIEWER: no OpenGL 3.3 core context; falling back to legacy GL\n");
    }
    use_core = win != NULL;
    if (!win) {
        base_hints();
        win = glfwCreateWindow(w, h, title, NULL, NULL);
        if (!win) return NULL;
        glfwMakeContextCurrent(win);
    }
#endif
    printf("INFO: renderer %s: %s, OpenGL %s\n", use_core ? "core" : "legacy",
           (const char*)glGetString(GL_RENDERER), (const char*)glGetString(GL_VERSION));
    fflush(stdout);
    return win;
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

/* ---------------- screenshot ---------------- */
/* The whole window (menus and prompt bar included); w, h are only used without a current context. */
int viewer_screenshot_ppm(const char* path, int w, int h) {
    GLFWwindow* cur = glfwGetCurrentContext();
    if (cur) glfwGetFramebufferSize(cur, &w, &h);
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
/* rgb (w * h * 3, rows bottom to top) from window pixels (x, y) .. (x + w, y + h) of the back buffer */
int viewer_read_pixels(unsigned char* rgb, int x, int y, int w, int h) {
    if (!rgb || w <= 0 || h <= 0) return 1;
    glReadBuffer(GL_BACK);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadPixels(x, y, w, h, GL_RGB, GL_UNSIGNED_BYTE, rgb);
    return 0;
}

/* ---------------- state shared by both back ends ---------------- */
static const signed char* font_bits = NULL;     /* 13 rows x 95 glyphs, bottom row first */
static float cur_color[4] = { 1.0f, 1.0f, 1.0f, 1.0f };
void viewer_text_set_font(const signed char* bits) { font_bits = bits; }
/* (x, y) in canvas pixels from its lower-left corner */
static int vp_w = 1, vp_h = 1;      /* current viewport in pixels (core thick lines) */
void viewer_gfx_set_viewport(int x, int y, int w, int h) {
    glViewport(x, y + canvas_bottom, w, h);
    vp_w = w > 0 ? w : 1; vp_h = h > 0 ? h : 1;
}
void viewer_gfx_clear(float r, float g, float b, float a) {
    glClearColor(r, g, b, a);
    glClear(GL_COLOR_BUFFER_BIT);
}

/* =================== core back end (OpenGL 3.3) =================== */
static GLuint box_prog = 0, gen_prog = 0;
static GLint  box_uOriginHi, box_uOriginLo, box_uOriginRem, box_uScale, box_uOffset, box_uMode, box_uColor;
static GLint  gen_uScale, gen_uOffset, gen_uColor, gen_uTex, gen_uSampler;
static GLuint box_vao = 0, stream_vbo = 0, gen_vao = 0, gen_vbo = 0;
static GLuint font_tex = 0, img_tex = 0;
static long long org_x = 0, org_y = 0;                              /* integer origin */
static float gen_scale[2] = { 1, 1 }, gen_offset[2] = { 0, 0 };   /* origin-relative */

/* One GPU buffer per layer slot, re-uploaded when the caller's generation or count changes. */
typedef struct { GLuint buf; int gen; int n; } BoxSlot;
static BoxSlot* slots = NULL;
static int nslots = 0;

static GLuint compile(GLenum type, const char* src) {
    GLuint sh = glCreateShader(type);
    glShaderSource(sh, 1, &src, NULL);
    glCompileShader(sh);
    GLint ok = 0;
    glGetShaderiv(sh, GL_COMPILE_STATUS, &ok);
    if (!ok) {
        char log[2048];
        glGetShaderInfoLog(sh, sizeof(log), NULL, log);
        fprintf(stderr, "MAGVIEWER: GL shader compile error: %s\n", log);
    }
    return sh;
}
static GLuint link_prog(const char* vs_src, const char* fs_src) {
    GLuint vs = compile(GL_VERTEX_SHADER, vs_src), fs = compile(GL_FRAGMENT_SHADER, fs_src);
    GLuint p = glCreateProgram();
    glAttachShader(p, vs);
    glAttachShader(p, fs);
    glLinkProgram(p);
    GLint ok = 0;
    glGetProgramiv(p, GL_LINK_STATUS, &ok);
    if (!ok) {
        char log[2048];
        glGetProgramInfoLog(p, sizeof(log), NULL, log);
        fprintf(stderr, "MAGVIEWER: GL program link error: %s\n", log);
    }
    glDeleteShader(vs);
    glDeleteShader(fs);
    return p;
}

/* Boxes: one instance per box, the two attributes read corners (x1,y1) and (x2,y2) of the
   8-int record; gl_VertexID picks the corner (mode 0: triangle strip, mode 1: line loop). */
static const char* BOX_VS =
    "#version 330 core\n"
    "layout(location=0) in ivec2 aP1;\n"
    "layout(location=1) in ivec2 aP2;\n"
    "uniform ivec2 uOriginHi; uniform ivec2 uOriginLo; uniform vec2 uOriginRem;\n"
    "uniform vec2 uScale; uniform vec2 uOffset; uniform int uMode;\n"
    "void main() {\n"
    "  int v = gl_VertexID; bool hx, hy;\n"
    "  if (uMode == 0) { hx = (v & 1) != 0; hy = (v & 2) != 0; }\n"
    "  else            { hx = (v == 1 || v == 2); hy = (v >= 2); }\n"
    "  ivec2 q = ivec2(hx ? aP2.x : aP1.x, hy ? aP2.y : aP1.y);\n"
    "  vec2 p = vec2((q >> 16) - uOriginHi) * 65536.0 + vec2((q & 0xFFFF) - uOriginLo) - uOriginRem;\n"
    "  gl_Position = vec4(p * uScale + uOffset, 0.0, 1.0);\n"
    "}\n";
static const char* COLOR_FS =
    "#version 330 core\n"
    "uniform vec4 uColor; out vec4 FragColor;\n"
    "void main() { FragColor = uColor; }\n";
/* Everything else: float positions relative to the origin, optional texture
   (uTex 1: glyph mask in .r, 2: RGB image). */
static const char* GEN_VS =
    "#version 330 core\n"
    "layout(location=0) in vec2 aPos;\n"
    "layout(location=1) in vec2 aUV;\n"
    "uniform vec2 uScale; uniform vec2 uOffset; out vec2 vUV;\n"
    "void main() { vUV = aUV; gl_Position = vec4(aPos * uScale + uOffset, 0.0, 1.0); }\n";
static const char* GEN_FS =
    "#version 330 core\n"
    "in vec2 vUV; uniform vec4 uColor; uniform int uTex; uniform sampler2D uSampler;\n"
    "out vec4 FragColor;\n"
    "void main() {\n"
    "  if (uTex == 1) { if (texture(uSampler, vUV).r < 0.5) discard; FragColor = uColor; }\n"
    "  else if (uTex == 2) FragColor = vec4(texture(uSampler, vUV).rgb, 1.0);\n"
    "  else FragColor = uColor;\n"
    "}\n";

static void core_init(void) {
    if (box_prog) return;
    box_prog = link_prog(BOX_VS, COLOR_FS);
    box_uOriginHi  = glGetUniformLocation(box_prog, "uOriginHi");
    box_uOriginLo  = glGetUniformLocation(box_prog, "uOriginLo");
    box_uOriginRem = glGetUniformLocation(box_prog, "uOriginRem");
    box_uScale     = glGetUniformLocation(box_prog, "uScale");
    box_uOffset    = glGetUniformLocation(box_prog, "uOffset");
    box_uMode      = glGetUniformLocation(box_prog, "uMode");
    box_uColor     = glGetUniformLocation(box_prog, "uColor");
    gen_prog = link_prog(GEN_VS, GEN_FS);
    gen_uScale   = glGetUniformLocation(gen_prog, "uScale");
    gen_uOffset  = glGetUniformLocation(gen_prog, "uOffset");
    gen_uColor   = glGetUniformLocation(gen_prog, "uColor");
    gen_uTex     = glGetUniformLocation(gen_prog, "uTex");
    gen_uSampler = glGetUniformLocation(gen_prog, "uSampler");

    glGenVertexArrays(1, &box_vao);
    glGenBuffers(1, &stream_vbo);
    glBindVertexArray(box_vao);
    glEnableVertexAttribArray(0);
    glEnableVertexAttribArray(1);
    glVertexAttribDivisor(0, 1);
    glVertexAttribDivisor(1, 1);

    glGenVertexArrays(1, &gen_vao);
    glGenBuffers(1, &gen_vbo);
    glBindVertexArray(gen_vao);
    glBindBuffer(GL_ARRAY_BUFFER, gen_vbo);
    glEnableVertexAttribArray(0);
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 4 * sizeof(float), (void*)0);
    glVertexAttribPointer(1, 2, GL_FLOAT, GL_FALSE, 4 * sizeof(float), (void*)(2 * sizeof(float)));
    glBindVertexArray(0);
}

/* Ortho projection (l..r, b..t). The origin is the rounded view centre: vertices are made
   origin-relative (exactly, in integers for boxes) before the float transform. */
static void core_set_ortho(double l, double r, double b, double t) {
    double sx = 2.0 / (r - l), sy = 2.0 / (t - b);
    org_x = llround(0.5 * (l + r));
    org_y = llround(0.5 * (b + t));
    gen_scale[0] = (float)sx;
    gen_scale[1] = (float)sy;
    gen_offset[0] = (float)(((double)org_x - l) * sx - 1.0);
    gen_offset[1] = (float)(((double)org_y - b) * sy - 1.0);
}

static void gen_begin(int tex) {
    glUseProgram(gen_prog);
    glUniform2f(gen_uScale, gen_scale[0], gen_scale[1]);
    glUniform2f(gen_uOffset, gen_offset[0], gen_offset[1]);
    glUniform4fv(gen_uColor, 1, cur_color);
    glUniform1i(gen_uTex, tex);
    glUniform1i(gen_uSampler, 0);
    glBindVertexArray(gen_vao);
    glBindBuffer(GL_ARRAY_BUFFER, gen_vbo);
}
/* Upload n vertices (x, y, u, v) and draw them. */
static void gen_draw(GLenum mode, const float* v, int n) {
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)n * 4 * sizeof(float), v, GL_STREAM_DRAW);
    glDrawArrays(mode, 0, n);
}

static void core_draw_boxes(int slot, int gen, const int* verts, int nbox, int outline) {
    GLuint buf = stream_vbo;
    int upload = 1;
    if (slot > 0) {
        if (slot > nslots) {
            BoxSlot* s = (BoxSlot*)realloc(slots, (size_t)slot * sizeof(BoxSlot));
            if (s) {
                for (int i = nslots; i < slot; ++i) { s[i].buf = 0; s[i].gen = -1; s[i].n = -1; }
                slots = s; nslots = slot;
            }
        }
        if (slot <= nslots) {
            BoxSlot* s = &slots[slot - 1];
            if (!s->buf) glGenBuffers(1, &s->buf);
            buf = s->buf;
            upload = s->gen != gen || s->n != nbox;
            s->gen = gen; s->n = nbox;
        }
    }
    glUseProgram(box_prog);
    long long ox_c = org_x < -2147483647LL ? -2147483647LL : (org_x > 2147483647LL ? 2147483647LL : org_x);
    long long oy_c = org_y < -2147483647LL ? -2147483647LL : (org_y > 2147483647LL ? 2147483647LL : org_y);
    int oxi = (int)ox_c, oyi = (int)oy_c;
    glUniform2i(box_uOriginHi, oxi >> 16, oyi >> 16);
    glUniform2i(box_uOriginLo, oxi & 0xFFFF, oyi & 0xFFFF);
    glUniform2f(box_uOriginRem, (float)(org_x - ox_c), (float)(org_y - oy_c));
    glUniform2f(box_uScale, gen_scale[0], gen_scale[1]);
    glUniform2f(box_uOffset, gen_offset[0], gen_offset[1]);
    glUniform1i(box_uMode, outline ? 1 : 0);
    glUniform4fv(box_uColor, 1, cur_color);
    glBindVertexArray(box_vao);
    glBindBuffer(GL_ARRAY_BUFFER, buf);
    if (upload) glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)nbox * 8 * sizeof(int), verts,
                             slot > 0 ? GL_STATIC_DRAW : GL_STREAM_DRAW);
    glVertexAttribIPointer(0, 2, GL_INT, 8 * sizeof(int), (void*)0);
    glVertexAttribIPointer(1, 2, GL_INT, 8 * sizeof(int), (void*)(4 * sizeof(int)));
    glDrawArraysInstanced(outline ? GL_LINE_LOOP : GL_TRIANGLE_STRIP, 0, 4, nbox);
    glBindVertexArray(0);
}

static void core_fill_rect(double x1, double y1, double x2, double y2) {
    float ax = (float)(x1 - org_x), ay = (float)(y1 - org_y);
    float bx = (float)(x2 - org_x), by = (float)(y2 - org_y);
    float v[16] = { ax, ay, 0, 0,  bx, ay, 0, 0,  ax, by, 0, 0,  bx, by, 0, 0 };
    gen_begin(0);
    gen_draw(GL_TRIANGLE_STRIP, v, 4);
}

/* xy are n (x, y) pairs in world coordinates. */
static void core_draw_xy(GLenum mode, const double* xy, int n) {
    float* v = (float*)malloc((size_t)n * 4 * sizeof(float));
    if (!v) return;
    for (int i = 0; i < n; ++i) {
        v[4 * i]     = (float)(xy[2 * i] - (double)org_x);
        v[4 * i + 1] = (float)(xy[2 * i + 1] - (double)org_y);
        v[4 * i + 2] = 0; v[4 * i + 3] = 0;
    }
    gen_begin(0);
    gen_draw(mode, v, n);
    free(v);
}

/* Closed polyline of the given pixel width as triangles (core profile lines are 1 pixel):
   each edge becomes a quad, extended by half the width at both ends so corners are filled. */
static void core_thick_loop(const double* xy, int n, float width) {
    double px = 2.0 / ((double)vp_w * gen_scale[0]), py = 2.0 / ((double)vp_h * gen_scale[1]);
    double hw = 0.5 * width;
    float* v = (float*)malloc((size_t)n * 6 * 4 * sizeof(float));
    if (!v) return;
    int m = 0;
    for (int i = 0; i < n; ++i) {
        double x0 = xy[2 * i], y0 = xy[2 * i + 1];
        double x1 = xy[2 * ((i + 1) % n)], y1 = xy[2 * ((i + 1) % n) + 1];
        double dx = (x1 - x0) / px, dy = (y1 - y0) / py, len = sqrt(dx * dx + dy * dy);   /* pixels */
        if (len <= 0) continue;
        double ux = dx / len * hw, uy = dy / len * hw;          /* along, half width, pixels */
        double ax = (x0 - org_x) - ux * px, ay = (y0 - org_y) - uy * py;
        double bx = (x1 - org_x) + ux * px, by = (y1 - org_y) + uy * py;
        double nx = -uy * px, ny = ux * py;                      /* normal, world units */
        double q[4][2] = { { ax + nx, ay + ny }, { ax - nx, ay - ny }, { bx - nx, by - ny }, { bx + nx, by + ny } };
        static const int t[6] = { 0, 1, 2, 0, 2, 3 };
        for (int k = 0; k < 6; ++k, ++m) {
            v[4 * m] = (float)q[t[k]][0]; v[4 * m + 1] = (float)q[t[k]][1];
            v[4 * m + 2] = 0; v[4 * m + 3] = 0;
        }
    }
    gen_begin(0);
    if (m > 0) gen_draw(GL_TRIANGLES, v, m);
    free(v);
}

/* Glyph atlas: 95 glyphs side by side, 760 x 13, one byte per pixel (0 / 255). */
static void make_font_texture(void) {
    enum { W = 95 * 8, H = 13 };
    unsigned char* img = (unsigned char*)calloc(W * H, 1);
    if (!img) return;
    for (int g = 0; g < 95; ++g)
        for (int r = 0; r < H; ++r) {
            unsigned char bits = (unsigned char)font_bits[g * 13 + r];
            for (int c = 0; c < 8; ++c)
                if (bits & (0x80 >> c)) img[r * W + g * 8 + c] = 255;
        }
    glGenTextures(1, &font_tex);
    glBindTexture(GL_TEXTURE_2D, font_tex);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R8, W, H, 0, GL_RED, GL_UNSIGNED_BYTE, img);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    free(img);
}

static void core_draw_text(float x, float y, const char* s, int n) {
    if (!font_tex) make_font_texture();
    float* v = (float*)malloc((size_t)n * 6 * 4 * sizeof(float));
    if (!v) return;
    const float du = 1.0f / 95.0f;
    float x0 = floorf(x) - (float)org_x, y0 = floorf(y) - (float)org_y;
    for (int i = 0; i < n; ++i) {
        int c = (unsigned char)s[i];
        if (c < 32 || c > 126) c = '?';
        float u0 = (float)(c - 32) * du, u1 = u0 + du;
        float ax = x0 + 8.0f * (float)i, bx = ax + 8.0f, ay = y0, by = y0 + 13.0f;
        float qd[24] = { ax, ay, u0, 0,  bx, ay, u1, 0,  bx, by, u1, 1,
                         ax, ay, u0, 0,  bx, by, u1, 1,  ax, by, u0, 1 };
        memcpy(v + (size_t)i * 24, qd, sizeof(qd));
    }
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, font_tex);
    gen_begin(1);
    gen_draw(GL_TRIANGLES, v, 6 * n);
    free(v);
}

static void core_draw_rgb(int x, int y, int w, int h, const unsigned char* rgb) {
    GLint vp[4];
    glGetIntegerv(GL_VIEWPORT, vp);
    if (!img_tex) {
        glGenTextures(1, &img_tex);
        glBindTexture(GL_TEXTURE_2D, img_tex);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    }
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, img_tex);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB8, w, h, 0, GL_RGB, GL_UNSIGNED_BYTE, rgb);
    glViewport(x, y + canvas_bottom, w, h);
    float sv[2] = { gen_scale[0], gen_scale[1] }, ov[2] = { gen_offset[0], gen_offset[1] };
    gen_scale[0] = gen_scale[1] = 1.0f;
    gen_offset[0] = gen_offset[1] = 0.0f;
    float v[16] = { -1, -1, 0, 0,  1, -1, 1, 0,  -1, 1, 0, 1,  1, 1, 1, 1 };
    gen_begin(2);
    gen_draw(GL_TRIANGLE_STRIP, v, 4);
    gen_scale[0] = sv[0]; gen_scale[1] = sv[1];
    gen_offset[0] = ov[0]; gen_offset[1] = ov[1];
    glViewport(vp[0], vp[1], vp[2], vp[3]);
}

/* =================== legacy back end (fixed-function, Linux) =================== */
#if HAVE_LEGACY
static void legacy_set_ortho(double l, double r, double b, double t) {
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(l, r, b, t, -1.0, 1.0);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
}
static void legacy_draw_boxes(const int* verts, int nbox, int outline) {
    glEnableClientState(GL_VERTEX_ARRAY);
    glVertexPointer(2, GL_INT, 0, verts);
    if (outline) glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
    glDrawArrays(GL_QUADS, 0, 4 * nbox);
    if (outline) glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
    glDisableClientState(GL_VERTEX_ARRAY);
}
static void legacy_fill_rect(double x1, double y1, double x2, double y2) {
    glBegin(GL_QUADS);
    glVertex2d(x1, y1); glVertex2d(x2, y1);
    glVertex2d(x2, y2); glVertex2d(x1, y2);
    glEnd();
}
static void legacy_draw_xy(GLenum mode, const double* xy, int n) {
    glBegin(mode);
    for (int i = 0; i < n; ++i) glVertex2d(xy[2 * i], xy[2 * i + 1]);
    glEnd();
}
static void legacy_draw_text(float x, float y, const char* s, int n) {
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glRasterPos2f(x, y);
    for (int i = 0; i < n; ++i) {
        int c = (unsigned char)s[i];
        if (c < 32 || c > 126) c = '?';
        glBitmap(8, 13, 0.0f, 0.0f, 8.0f, 0.0f, (const GLubyte*)(font_bits + (c - 32) * 13));
    }
}
static void legacy_draw_rgb(int x, int y, int w, int h, const unsigned char* rgb) {
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glWindowPos2i(x, y + canvas_bottom);
    glDrawPixels(w, h, GL_RGB, GL_UNSIGNED_BYTE, rgb);
}
#define LEGACY(call) else { call; }
#else
#define LEGACY(call)
#endif

/* =================== public drawing API (magviewer.f90) =================== */
void viewer_gfx_init(void) {
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    if (use_core) core_init();
}
void viewer_gfx_free_slots(void) {
    if (use_core && slots) {
        for (int i = 0; i < nslots; ++i) {
            if (slots[i].buf) glDeleteBuffers(1, &slots[i].buf);
        }
    }
    free(slots);
    slots = NULL;
    nslots = 0;
}
int viewer_gfx_is_core(void) { return use_core; }
void viewer_gfx_set_ortho(double l, double r, double b, double t) {
    if (use_core) core_set_ortho(l, r, b, t);
    LEGACY(legacy_set_ortho(l, r, b, t))
}
void viewer_gfx_set_color(float r, float g, float b, float a) {
    cur_color[0] = r; cur_color[1] = g; cur_color[2] = b; cur_color[3] = a;
#if HAVE_LEGACY
    if (!use_core) glColor4f(r, g, b, a);
#endif
}
/* nbox boxes of 8 ints each (x1,y1 x2,y1 x2,y2 x1,y2) in the current colour; outline /= 0 draws
   the edges. slot > 0 keeps the boxes in GPU buffer `slot` (one per layer) and uploads them
   again only when gen or nbox differ from the previous call for that slot. */
void viewer_gfx_draw_boxes(int slot, int gen, const int* verts, int nbox, int outline) {
    if (!verts || nbox <= 0) return;
    if (use_core) core_draw_boxes(slot, gen, verts, nbox, outline);
    LEGACY(legacy_draw_boxes(verts, nbox, outline))
}
void viewer_gfx_fill_rect(double x1, double y1, double x2, double y2) {
    if (use_core) core_fill_rect(x1, y1, x2, y2);
    LEGACY(legacy_fill_rect(x1, y1, x2, y2))
}
/* xy: 3 * ntri (x, y) pairs */
void viewer_gfx_draw_triangles(const double* xy, int ntri) {
    if (!xy || ntri <= 0) return;
    if (use_core) core_draw_xy(GL_TRIANGLES, xy, 3 * ntri);
    LEGACY(legacy_draw_xy(GL_TRIANGLES, xy, 3 * ntri))
}
/* Fill, inside the view (x1,y1)-(x2,y2), every point with a non-zero winding number: +1 for each anticlockwise
   and -1 for each clockwise triangle that covers it.  Fans of polygon rings (any vertex as the apex, holes
   the other way round) thus give the polygon without a triangulation, and overlaps are blended once. */
void viewer_gfx_fill_winding(const double* xy, int ntri, double x1, double y1, double x2, double y2) {
    if (!xy || ntri <= 0) return;
    const int chunk = 1 << 20;
    const double q[12] = { x1, y1, x2, y1, x2, y2, x1, y1, x2, y2, x1, y2 };
    glClearStencil(0);
    glStencilMask(0xff);
    glClear(GL_STENCIL_BUFFER_BIT);
    glEnable(GL_STENCIL_TEST);
    glColorMask(0, 0, 0, 0);
    glStencilFunc(GL_ALWAYS, 0, 0xff);
    glEnable(GL_CULL_FACE);
    for (int back = 0; back < 2; ++back) {
        glCullFace(back ? GL_FRONT : GL_BACK);
        glStencilOp(GL_KEEP, GL_KEEP, back ? GL_DECR_WRAP : GL_INCR_WRAP);
        for (int i = 0; i < ntri; i += chunk) viewer_gfx_draw_triangles(xy + 6 * (size_t)i, ntri - i < chunk ? ntri - i : chunk);
    }
    glDisable(GL_CULL_FACE);
    glColorMask(1, 1, 1, 1);
    glStencilFunc(GL_NOTEQUAL, 0, 0xff);
    glStencilOp(GL_KEEP, GL_KEEP, GL_KEEP);
    viewer_gfx_draw_triangles(q, 2);
    glDisable(GL_STENCIL_TEST);
}
/* n separate lines, one pixel wide. */
void viewer_gfx_draw_segments(const double* xy, int n) {
    const int chunk = 1 << 20;
    if (!xy) return;
    for (int i = 0; i < n; i += chunk) {
        const int m = n - i < chunk ? n - i : chunk;
        if (use_core) core_draw_xy(GL_LINES, xy + 4 * (size_t)i, 2 * m);
        LEGACY(legacy_draw_xy(GL_LINES, xy + 4 * (size_t)i, 2 * m))
    }
}
/* width in pixels; the core profile only has 1-pixel lines, so wider loops are triangles there. */
void viewer_gfx_draw_line_loop(const double* xy, int n, float width) {
    if (!xy || n <= 0) return;
    if (use_core) {
        if (width > 1.5f) core_thick_loop(xy, n, width);
        else core_draw_xy(GL_LINE_LOOP, xy, n);
    }
#if HAVE_LEGACY
    else {
        glLineWidth(width);
        legacy_draw_xy(GL_LINE_LOOP, xy, n);
        glLineWidth(1.0f);
    }
#else
    (void)width;
#endif
}
/* Draw s[0..n) with the lower-left of the first glyph cell at (x, y) in the current projection
   (callers use a pixel projection), in the current colour. Characters outside 32..126 draw
   as '?'. */
void viewer_draw_text(float x, float y, const char* s, int n) {
    if (!font_bits || n <= 0) return;
    if (use_core) core_draw_text(x, y, s, n);
    LEGACY(legacy_draw_text(x, y, s, n))
}
/* Draw a w x h RGB image (rows bottom to top) with its lower-left pixel at canvas pixel (x, y). */
void viewer_draw_rgb(int x, int y, int w, int h, const unsigned char* rgb) {
    if (w <= 0 || h <= 0 || !rgb) return;
    if (use_core) core_draw_rgb(x, y, w, h, rgb);
    LEGACY(legacy_draw_rgb(x, y, w, h, rgb))
}
