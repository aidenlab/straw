#pragma once
// Settings and interruption shared by every download.
#include "straw.h"
namespace straw_network {
// The calling thread's check; see setStrawInterruptCheck.
StrawInterruptCheck &interruptCheck();
// Connection limits, and the check above while a transfer runs.
void prepare(CURL *curl);
void throwIfInterrupted(CURLcode result);
}
