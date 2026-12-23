from pathlib import Path
p=Path('sum_linear.hpp')
s=p.read_text().replace('int top=requested<0 ? max(0,b-ceil_log2(k)) : requested;', '''// A suffix table of at most 8*ceilpow2(k) entries. Prefer 4096
        // entries once k reaches 512. Keep at least ceilpow2(k) if B permits.
        int bits=ceil_log2(k);
        int target=max(bits,min(bits+3,12));
        int top=requested<0 ? max(0,b-target) : requested;''')
p.write_text(s)
