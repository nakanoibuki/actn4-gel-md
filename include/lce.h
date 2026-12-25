#ifndef ACTN4_LCE_H
#define ACTN4_LCE_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef NO_X11
#include <X11/Xlib.h>

int glce_init(int, int);
int glce_end(void);
int glce_color(int, int, int);
int glce_sphere(float, float, float, float);
int glce_display(void);
int glce_cylinder(float, float, float, float, float, float, float);
int glce_boundary(void);
#endif

double nlce_random(void);
int init_nlce_random(unsigned int);

#endif /* ACTN4_LCE_H */
