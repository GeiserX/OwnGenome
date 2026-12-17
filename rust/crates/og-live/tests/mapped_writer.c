/* The mapped writer of port_viewer.rs: holds a shared writable mapping of
 * the file argv[1] open. For each line of stdin, the bytes of the file that
 * line names are copied into the mapping, and "ok" is printed. On EOF it
 * unmaps. A copy into pages that are already writable leaves the file's
 * size, mtime and ctime as they were, so only the bytes tell. */
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

int main(int argc, char **argv) {
    if (argc != 2) {
        return 2;
    }
    int fd = open(argv[1], O_RDWR);
    struct stat st;
    if (fd < 0 || fstat(fd, &st) != 0 || st.st_size == 0) {
        return 1;
    }
    size_t size = (size_t)st.st_size;
    char *map = mmap(NULL, size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    char *buf = malloc(size);
    if (map == MAP_FAILED || buf == NULL) {
        return 1;
    }
    char line[4096];
    while (fgets(line, sizeof line, stdin) != NULL) {
        line[strcspn(line, "\n")] = 0;
        FILE *from = fopen(line, "rb");
        if (from == NULL || fread(buf, 1, size, from) != size) {
            return 1;
        }
        fclose(from);
        memcpy(map, buf, size);
        puts("ok");
        fflush(stdout);
    }
    munmap(map, size);
    free(buf);
    close(fd);
    return 0;
}
