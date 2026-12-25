#ifndef ACTN4_DISPLAY_H
#define ACTN4_DISPLAY_H

#include "state.h"

void display_init(const SimState *st);
void display_render(const SimState *st);
void display_close(const SimState *st);
void display_dump_state(const SimState *st);

#endif /* ACTN4_DISPLAY_H */
