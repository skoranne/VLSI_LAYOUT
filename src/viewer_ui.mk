# viewer_ui.mk - MAGVIEWER menus, prompt bar, language-model client and MCP server (viewer_ui.cpp,
# Dear ImGui in third_party/imgui, nlohmann/json in third_party/nlohmann). Included by
# Makefile.mac / Makefile.ifx / Makefile.nvf; they define GLFW_INC. Needs libcurl and zlib.
IMGUI_DIR   := third_party/imgui
UI_CXX      ?= $(CXX)
UI_CXXFLAGS ?= -O2 -std=c++17
UI_INC      := -I$(IMGUI_DIR) -Ithird_party $(addprefix -I,$(GLFW_INC))
UI_OBJS     := ui_imgui.o ui_imgui_draw.o ui_imgui_tables.o ui_imgui_widgets.o ui_imgui_glfw.o \
               ui_imgui_gl3.o ui_imgui_gl2.o viewer_ui.o viewer_curves.o viewer_project.o
UI_LIBS     ?= -lcurl -lz
IMGUI_HDRS  := $(IMGUI_DIR)/imgui.h $(IMGUI_DIR)/imconfig.h $(IMGUI_DIR)/imgui_internal.h

ui_imgui.o: $(IMGUI_DIR)/imgui.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
ui_imgui_draw.o: $(IMGUI_DIR)/imgui_draw.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
ui_imgui_tables.o: $(IMGUI_DIR)/imgui_tables.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
ui_imgui_widgets.o: $(IMGUI_DIR)/imgui_widgets.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
ui_imgui_glfw.o: $(IMGUI_DIR)/backends/imgui_impl_glfw.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
ui_imgui_gl3.o: $(IMGUI_DIR)/backends/imgui_impl_opengl3.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
ui_imgui_gl2.o: viewer_ui_gl2.cpp $(IMGUI_HDRS)
	$(UI_CXX) $(UI_CXXFLAGS) $(UI_INC) -c $< -o $@
# polygons and MULTIGONs drawn as they are (viewer_curves.cpp, database in db/)
viewer_curves.o: viewer_curves.cpp db/layoutdb.h db/layoutdb_internal.hpp db/multigon.hpp db/oasis_codec.hpp db/flat_xform.hpp
	$(UI_CXX) $(UI_CXXFLAGS) -Wall -c $< -o $@
viewer_ui.o: viewer_ui.cpp $(IMGUI_HDRS) third_party/nlohmann/json.hpp
	$(UI_CXX) $(UI_CXXFLAGS) -Wall $(UI_INC) -c $< -o $@
viewer_project.o: viewer_project.cpp viewer_project.hpp third_party/nlohmann/json.hpp
	$(UI_CXX) $(UI_CXXFLAGS) -Wall $(UI_INC) -c $< -o $@
