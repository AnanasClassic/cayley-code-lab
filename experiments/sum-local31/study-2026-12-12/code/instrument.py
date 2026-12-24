"""Add recording and a shared monotonic time origin to upstream code."""
from pathlib import Path
import sys

def replace_once(text, needle, replacement):
    if text.count(needle) != 1:
        raise ValueError(f"source version mismatch: {needle}")
    return text.replace(needle, replacement)

def rw(path):
    text = path.read_text()
    needle = "if (weight < p->min_w) p->min_w = weight;"
    hook = r'''if (weight < p->min_w && getenv("STUDY_CLOCK")) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    printf("W %.9f %d", t.tv_sec + t.tv_nsec*1e-9 - atof(getenv("STUDY_CLOCK")), weight);
    for (int i = 0; i < weight; ++i) printf(" %d", arr[i] + 1);
    puts(""); fflush(stdout);
  }
  '''
    path.write_text("#include <time.h>\n" + replace_once(text, needle, hook + needle))

def full(source, dest):
    text = source.read_text()
    needle = "double now(){return chrono::duration<double>(Clock::now()-startTime).count();}"
    clock = """double now(){
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    static const char* initial = getenv("STUDY_CLOCK");
    static const double start = initial ? stod(initial) : double(t.tv_sec) + double(t.tv_nsec)*1e-9;
    return double(t.tv_sec) + double(t.tv_nsec)*1e-9 - start;
}"""
    dest.write_text("#include <time.h>\n" + replace_once(text, needle, clock))

if __name__ == "__main__":
    if sys.argv[1] == "rw":
        rw(Path(sys.argv[2]))
    else:
        full(Path(sys.argv[2]), Path(sys.argv[3]))
