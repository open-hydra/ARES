/* The size of a file on disk, its cut to a size and its close, for the files ARES writes row by row (IO_Rows.f90). Fortran's
 * INQUIRE of a file the program holds open counts, with gfortran, what is still in the buffer of its unit.
 */
#define _FILE_OFFSET_BITS 64
#include <stdint.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

/* The size of the file path in bytes, -1 when there is none */
int64_t ares_rows_size(const char *path)
{
    struct stat st;
    return stat(path, &st) == 0 ? (int64_t) st.st_size : -1;
}

/* Cuts the file path to size bytes: 0, or -1 when it cannot */
int ares_rows_cut(const char *path, int64_t size)
{
    return truncate(path, (off_t) size);
}

/* Closes the descriptor fd when it is still the file path, open */
void ares_rows_release(const char *path, int fd)
{
    struct stat f, p;
    if (fstat(fd, &f) == 0 && stat(path, &p) == 0 && f.st_dev == p.st_dev && f.st_ino == p.st_ino) close(fd);
}
