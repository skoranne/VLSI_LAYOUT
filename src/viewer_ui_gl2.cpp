// ImGui's OpenGL 2 back end, used by MAGVIEWER's menus when the legacy renderer is active
// (MAGVIEWER_GL=legacy or no OpenGL 3.3). Built only where <GL/gl.h> exists; never on macOS.
#if !defined(__APPLE__) && __has_include(<GL/gl.h>)
#include "third_party/imgui/backends/imgui_impl_opengl2.cpp"
#endif
