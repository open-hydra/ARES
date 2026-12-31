/* The largest file the process may write [bytes], a negative one for no limit but the hard one: a write past it fails as on a
   full disk. The signal the system sends with the failure is ignored from here on: the run-time library of gfortran puts its own
   handler in place at the start of the program, over the one that the program inherits. Returns 0, or the errno. */
#define _POSIX_C_SOURCE 200809L
#define _XOPEN_SOURCE 700
#include <errno.h>
#include <signal.h>
#include <sys/resource.h>

int file_limit(long long bytes)
{
  struct rlimit r;
  if (signal(SIGXFSZ, SIG_IGN) == SIG_ERR) return errno;
  if (getrlimit(RLIMIT_FSIZE, &r) != 0) return errno;
  r.rlim_cur = bytes >= 0 ? (rlim_t)bytes : r.rlim_max;
  return setrlimit(RLIMIT_FSIZE, &r) == 0 ? 0 : errno;
}

/* The most files the process may have open: 0, or the errno */
int open_limit(int files)
{
  struct rlimit r;
  if (getrlimit(RLIMIT_NOFILE, &r) != 0) return errno;
  r.rlim_cur = (rlim_t)files;
  return setrlimit(RLIMIT_NOFILE, &r) == 0 ? 0 : errno;
}
