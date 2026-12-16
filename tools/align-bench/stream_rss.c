/* Linux carries the pre-exec RSS high-water mark into wait4. Fork the CLI
 * from a small, fresh process, not the Python driver. Use the same monotonic
 * clock as the reader and keep the probe's startup and reporting untimed. */
#define _GNU_SOURCE
#include <errno.h>
#include <stdio.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

static long long now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) < 0) {
        perror("clock_gettime");
        _exit(1);
    }
    return (long long)t.tv_sec * 1000000000 + t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    long long start = now();
    pid_t pid = fork();
    if (pid < 0) {
        perror("fork");
        return 1;
    }
    if (!pid) {
        execvp(argv[2], argv + 2);
        perror(argv[2]);
        _exit(127);
    }
    close(STDOUT_FILENO); /* The reader should see EOF when the CLI exits. */
    int status;
    struct rusage usage;
    while (wait4(pid, &status, 0, &usage) < 0) {
        if (errno == EINTR) continue;
        perror("wait4");
        return 1;
    }
    long long end = now();
    if (!WIFEXITED(status)) return 128 + WTERMSIG(status);
    if (WEXITSTATUS(status)) return WEXITSTATUS(status);
    FILE *report = fopen(argv[1], "w");
    if (!report) {
        perror(argv[1]);
        return 1;
    }
    int n = fprintf(report, "%lld %lld %ld\n", start, end, usage.ru_maxrss);
    return fclose(report) != 0 || n < 0;
}
