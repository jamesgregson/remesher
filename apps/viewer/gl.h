// System OpenGL 3.3 core headers, matching what slikui's OpenGL backend uses.
#ifndef VIEWER_GL_H
#define VIEWER_GL_H

#if defined(__APPLE__)
#define GL_SILENCE_DEPRECATION 1
#include <OpenGL/gl3.h>
#elif defined(__linux__)
#define GL_GLEXT_PROTOTYPES 1
#include <GL/gl.h>
#include <GL/glext.h>
#else
#error "the viewer uses the system OpenGL 3.3 headers, which are only set up for macOS and Linux"
#endif

#endif
