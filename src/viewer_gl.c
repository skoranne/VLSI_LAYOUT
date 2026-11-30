/* viewer_gl.c - small C helpers for MAGVIEWER (magviewer.f90).
 *  - Input: GLFW key / character / scroll / mouse-button callbacks push events into a ring
 *    buffer that Fortran drains once per frame (viewer_input_next). This avoids Fortran
 *    procedure-pointer callbacks and makes edge-triggered keys reliable ('?', '1'..'0', ...).
 *  - Drawing: every GL call of the viewer goes through the viewer_gfx_* API below, which has
 *    two back ends:
 *      macOS: OpenGL 3.3 core (forward-compatible; the only profile macOS gives above 2.1).
 *             Boxes are drawn instanced from the layer arrays as they are (8 ints per box,
 *             corners x1,y1 x2,y1 x2,y2 x1,y2); the shader subtracts an integer origin near
 *             the view centre before converting to float, so large DBU coordinates keep their
 *             precision. Text uses a glyph texture built from the 8x13 font, images a texture.
 *      other: the legacy fixed-function path (system libGL, compatibility profile: glBegin,
 *             client vertex arrays, glBitmap text, glDrawPixels). Prototypes are declared here
 *             because the Linux build hosts have no GL development headers.
 *  - Screenshot: glReadPixels of the back buffer to a binary PPM.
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
#define VIEWER_GL_CORE 1
#else
typedef unsigned int GLenum;
typedef unsigned int GLbitfield;
typedef int GLint;
typedef int GLsizei;
typedef float GLfloat;
typedef double GLdouble;
typedef unsigned char GLubyte;
extern void glRasterPos2f(GLfloat x, GLfloat y);
extern void glBitmap(GLsizei w, GLsizei h, GLfloat xo, GLfloat yo, GLfloat xm, GLfloat ym, const GLubyte* b);
extern void glPixelStorei(GLenum p, GLint v);
extern void glReadBuffer(GLenum m);
extern void glReadPixels(GLint x, GLint y, GLsizei w, GLsizei h, GLenum f, GLenum t, void* d);
extern void glFinish(void);
extern void glWindowPos2i(GLint x, GLint y);
extern void glDrawPixels(GLsizei w, GLsizei h, GLenum f, GLenum t, const void* d);
extern void glViewport(GLint x, GLint y, GLsizei w, GLsizei h);
extern void glClearColor(GLfloat r, GLfloat g, GLfloat b, GLfloat a);
extern void glClear(GLbitfield m);
extern void glEnable(GLenum c);
extern void glDisable(GLenum c);
extern void glBlendFunc(GLenum s, GLenum d);
extern void glMatrixMode(GLenum m);
extern void glLoadIdentity(void);
extern void glOrtho(GLdouble l, GLdouble r, GLdouble b, GLdouble t, GLdouble n, GLdouble f);
extern void glColor4f(GLfloat r, GLfloat g, GLfloat b, GLfloat a);
extern void glBegin(GLenum m);
extern void glEnd(void);
extern void glVertex2f(GLfloat x, GLfloat y);
extern void glVertex2d(GLdouble x, GLdouble y);
extern void glEnableClientState(GLenum a);
extern void glDisableClientState(GLenum a);
extern void glVertexPointer(GLint size, GLenum type, GLsizei stride, const void* p);
extern void glDrawArrays(GLenum mode, GLint first, GLsizei count);
extern void glPolygonMode(GLenum face, GLenum mode);
extern void glLineWidth(GLfloat w);
#define GL_UNPACK_ALIGNMENT 0x0CF5
#define GL_PACK_ALIGNMENT 0x0D05
#define GL_RGB 0x1907
#define GL_UNSIGNED_BYTE 0x1401
#define GL_BACK 0x0405
#define GL_COLOR_BUFFER_BIT 0x00004000
#define GL_DEPTH_TEST 0x0B71
#define GL_BLEND 0x0BE2
#define GL_SRC_ALPHA 0x0302
#define GL_ONE_MINUS_SRC_ALPHA 0x0303
#define GL_PROJECTION 0x1701
#define GL_MODELVIEW 0x1700
#define GL_QUADS 0x0007
#define GL_TRIANGLES 0x0004
#define GL_LINE_LOOP 0x0002
#define GL_INT 0x1404
#define GL_VERTEX_ARRAY 0x8074
#define GL_FRONT_AND_BACK 0x0408
#define GL_LINE 0x1B01
#define GL_FILL 0x1B02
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
/* Before window creation. macOS: a 3.3 core context (forward-compatible) and a framebuffer of
   window size on Retina displays (the viewer works in window pixels throughout). Linux:
   MAGVIEWER_EGL=1 creates the context through EGL instead of GLX (works on X servers without
   GLX, e.g. a VNC server, with Mesa's software renderer). */
void viewer_context_hints(void) {
#ifdef __APPLE__
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
    glfwWindowHint(GLFW_COCOA_RETINA_FRAMEBUFFER, GLFW_FALSE);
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

/* ---------------- drawing state shared by both back ends ---------------- */
static const signed char* font_bits = NULL;     /* 13 rows x 95 glyphs, bottom row first */
static float cur_color[4] = { 1.0f, 1.0f, 1.0f, 1.0f };
void viewer_text_set_font(const signed char* bits) { font_bits = bits; }
void viewer_gfx_set_viewport(int x, int y, int w, int h) { glViewport(x, y, w, h); }
void viewer_gfx_clear(float r, float g, float b, float a) {
    glClearColor(r, g, b, a);
    glClear(GL_COLOR_BUFFER_BIT);
}

#ifdef VIEWER_GL_CORE
/* =================== OpenGL 3.3 core back end (macOS) =================== */
static GLuint box_prog = 0, gen_prog = 0;
static GLint  box_uOrigin, box_uScale, box_uOffset, box_uMode, box_uColor;
static GLint  gen_uScale, gen_uOffset, gen_uColor, gen_uTex, gen_uSampler;
static GLuint box_vao = 0, box_vbo = 0, gen_vao = 0, gen_vbo = 0;
static GLuint font_tex = 0, img_tex = 0;
static double proj_l = 0, proj_b = 0, proj_sx = 1, proj_sy = 1;   /* current ortho */
static long long org_x = 0, org_y = 0;                                /* integer origin */
static float gen_scale[2] = { 1, 1 }, gen_offset[2] = { 0, 0 };     /* origin-relative */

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
    "uniform ivec2 uOrigin; uniform vec2 uScale; uniform vec2 uOffset; uniform int uMode;\n"
    "void main() {\n"
    "  int v = gl_VertexID; bool hx, hy;\n"
    "  if (uMode == 0) { hx = (v & 1) != 0; hy = (v & 2) != 0; }\n"
    "  else            { hx = (v == 1 || v == 2); hy = (v >= 2); }\n"
    "  ivec2 p = ivec2(hx ? aP2.x : aP1.x, hy ? aP2.y : aP1.y) - uOrigin;\n"
    "  gl_Position = vec4(vec2(p) * uScale + uOffset, 0.0, 1.0);\n"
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

void viewer_gfx_init(void) {
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    if (box_prog) return;
    box_prog = link_prog(BOX_VS, COLOR_FS);
    box_uOrigin = glGetUniformLocation(box_prog, "uOrigin");
    box_uScale  = glGetUniformLocation(box_prog, "uScale");
    box_uOffset = glGetUniformLocation(box_prog, "uOffset");
    box_uMode   = glGetUniformLocation(box_prog, "uMode");
    box_uColor  = glGetUniformLocation(box_prog, "uColor");
    gen_prog = link_prog(GEN_VS, GEN_FS);
    gen_uScale   = glGetUniformLocation(gen_prog, "uScale");
    gen_uOffset  = glGetUniformLocation(gen_prog, "uOffset");
    gen_uColor   = glGetUniformLocation(gen_prog, "uColor");
    gen_uTex     = glGetUniformLocation(gen_prog, "uTex");
    gen_uSampler = glGetUniformLocation(gen_prog, "uSampler");

    glGenVertexArrays(1, &box_vao);
    glGenBuffers(1, &box_vbo);
    glBindVertexArray(box_vao);
    glBindBuffer(GL_ARRAY_BUFFER, box_vbo);
    glEnableVertexAttribArray(0);
    glEnableVertexAttribArray(1);
    glVertexAttribIPointer(0, 2, GL_INT, 8 * sizeof(int), (void*)0);
    glVertexAttribIPointer(1, 2, GL_INT, 8 * sizeof(int), (void*)(4 * sizeof(int)));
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
void viewer_gfx_set_ortho(double l, double r, double b, double t) {
    proj_l = l; proj_b = b;
    proj_sx = 2.0 / (r - l);
    proj_sy = 2.0 / (t - b);
    org_x = llround(0.5 * (l + r));
    org_y = llround(0.5 * (b + t));
    gen_scale[0] = (float)proj_sx;
    gen_scale[1] = (float)proj_sy;
    gen_offset[0] = (float)(((double)org_x - l) * proj_sx - 1.0);
    gen_offset[1] = (float)(((double)org_y - b) * proj_sy - 1.0);
}
void viewer_gfx_set_color(float r, float g, float b, float a) {
    cur_color[0] = r; cur_color[1] = g; cur_color[2] = b; cur_color[3] = a;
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

/* nbox boxes of 8 ints each (x1,y1 x2,y1 x2,y2 x1,y2), in the current colour. */
void viewer_gfx_draw_boxes(const int* verts, int nbox, int outline) {
    if (!verts || nbox <= 0) return;
    glUseProgram(box_prog);
    glUniform2i(box_uOrigin, (GLint)org_x, (GLint)org_y);
    glUniform2f(box_uScale, gen_scale[0], gen_scale[1]);
    glUniform2f(box_uOffset, gen_offset[0], gen_offset[1]);
    glUniform1i(box_uMode, outline ? 1 : 0);
    glUniform4fv(box_uColor, 1, cur_color);
    glBindVertexArray(box_vao);
    glBindBuffer(GL_ARRAY_BUFFER, box_vbo);
    glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)nbox * 8 * sizeof(int), verts, GL_STREAM_DRAW);
    glDrawArraysInstanced(outline ? GL_LINE_LOOP : GL_TRIANGLE_STRIP, 0, 4, nbox);
    glBindVertexArray(0);
}

void viewer_gfx_fill_rect(double x1, double y1, double x2, double y2) {
    float ax = (float)(x1 - org_x), ay = (float)(y1 - org_y);
    float bx = (float)(x2 - org_x), by = (float)(y2 - org_y);
    float v[16] = { ax, ay, 0, 0,  bx, ay, 0, 0,  ax, by, 0, 0,  bx, by, 0, 0 };
    gen_begin(0);
    gen_draw(GL_TRIANGLE_STRIP, v, 4);
}

/* Shared by triangles / line loops: xy are n (x, y) pairs in world coordinates. */
static void draw_xy(GLenum mode, const double* xy, int n) {
    if (!xy || n <= 0) return;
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
void viewer_gfx_draw_triangles(const double* xy, int ntri) { draw_xy(GL_TRIANGLES, xy, 3 * ntri); }
/* Core profile (forward-compatible) only has 1-pixel lines; the width is ignored. */
void viewer_gfx_draw_line_loop(const double* xy, int n, float width) {
    (void)width;
    draw_xy(GL_LINE_LOOP, xy, n);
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

/* Draw s[0..n) with the lower-left of the first glyph cell at (x, y) in the current projection
   (callers use a pixel projection), in the current colour. Characters outside 32..126 draw
   as '?'. */
void viewer_draw_text(float x, float y, const char* s, int n) {
    if (!font_bits || n <= 0) return;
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
        float q[24] = { ax, ay, u0, 0,  bx, ay, u1, 0,  bx, by, u1, 1,
                        ax, ay, u0, 0,  bx, by, u1, 1,  ax, by, u0, 1 };
        memcpy(v + (size_t)i * 24, q, sizeof(q));
    }
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, font_tex);
    gen_begin(1);
    gen_draw(GL_TRIANGLES, v, 6 * n);
    free(v);
}

/* Draw a w x h RGB image (rows bottom to top) with its lower-left pixel at window pixel (x, y). */
void viewer_draw_rgb(int x, int y, int w, int h, const unsigned char* rgb) {
    if (w <= 0 || h <= 0 || !rgb) return;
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
    glViewport(x, y, w, h);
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

#else
/* =================== legacy fixed-function back end =================== */
void viewer_gfx_init(void) {
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
}
void viewer_gfx_set_ortho(double l, double r, double b, double t) {
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(l, r, b, t, -1.0, 1.0);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
}
void viewer_gfx_set_color(float r, float g, float b, float a) {
    cur_color[0] = r; cur_color[1] = g; cur_color[2] = b; cur_color[3] = a;
    glColor4f(r, g, b, a);
}
void viewer_gfx_draw_boxes(const int* verts, int nbox, int outline) {
    if (!verts || nbox <= 0) return;
    glEnableClientState(GL_VERTEX_ARRAY);
    glVertexPointer(2, GL_INT, 0, verts);
    if (outline) glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
    glDrawArrays(GL_QUADS, 0, 4 * nbox);
    if (outline) glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
    glDisableClientState(GL_VERTEX_ARRAY);
}
void viewer_gfx_fill_rect(double x1, double y1, double x2, double y2) {
    glBegin(GL_QUADS);
    glVertex2d(x1, y1); glVertex2d(x2, y1);
    glVertex2d(x2, y2); glVertex2d(x1, y2);
    glEnd();
}
void viewer_gfx_draw_triangles(const double* xy, int ntri) {
    if (!xy || ntri <= 0) return;
    glBegin(GL_TRIANGLES);
    for (int i = 0; i < 3 * ntri; ++i) glVertex2d(xy[2 * i], xy[2 * i + 1]);
    glEnd();
}
void viewer_gfx_draw_line_loop(const double* xy, int n, float width) {
    if (!xy || n <= 0) return;
    glLineWidth(width);
    glBegin(GL_LINE_LOOP);
    for (int i = 0; i < n; ++i) glVertex2d(xy[2 * i], xy[2 * i + 1]);
    glEnd();
    glLineWidth(1.0f);
}
void viewer_draw_text(float x, float y, const char* s, int n) {
    if (!font_bits || n <= 0) return;
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glRasterPos2f(x, y);
    for (int i = 0; i < n; ++i) {
        int c = (unsigned char)s[i];
        if (c < 32 || c > 126) c = '?';
        glBitmap(8, 13, 0.0f, 0.0f, 8.0f, 0.0f, (const GLubyte*)(font_bits + (c - 32) * 13));
    }
}
void viewer_draw_rgb(int x, int y, int w, int h, const unsigned char* rgb) {
    if (w <= 0 || h <= 0 || !rgb) return;
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glWindowPos2i(x, y);
    glDrawPixels(w, h, GL_RGB, GL_UNSIGNED_BYTE, rgb);
}
#endif
