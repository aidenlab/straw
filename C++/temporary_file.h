#ifndef STRAW_TEMPORARY_FILE_H
#define STRAW_TEMPORARY_FILE_H

#include <cstdlib>

#ifdef _WIN32
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <io.h>
#include <share.h>
#include <sys/stat.h>
#else
#include <unistd.h>
#endif

// Create an exclusive temporary file beside the eventual output.
inline int strawCreateTemporaryFile(char *name) {
#ifdef _WIN32
    const size_t size = std::strlen(name) + 1;
    for (;;) {
        if (_mktemp_s(name, size) != 0)
            return -1;
        int fd;
        const int error = _sopen_s(&fd, name, _O_CREAT | _O_EXCL | _O_RDWR | _O_BINARY,
                                   _SH_DENYNO, _S_IREAD | _S_IWRITE);
        if (error != EEXIST)
            return error == 0 ? fd : -1;
        std::memcpy(name + size - 7, "XXXXXX", 6);
    }
#else
    return mkstemp(name);
#endif
}

inline void strawCloseFileDescriptor(int fd) {
#ifdef _WIN32
    _close(fd);
#else
    close(fd);
#endif
}

#endif
