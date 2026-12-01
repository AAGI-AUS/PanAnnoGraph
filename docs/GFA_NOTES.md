# GFA 1.1 quick reference (the subset used here)

Tab-separated.

| Line | Fields | Meaning |
|---|---|---|
| `H` | `H  VN:Z:1.1` | Header |
| `S` | `S  id  sequence  [tags]` | Segment (node) |
| `L` | `L  from  orient  to  orient  overlap` | Link (edge); overlap is `0M` in Minigraph-Cactus |
| `P` | `P  name  seg1+,seg2-,...  overlaps` | Path |
| `W` | `W  sample  hap  seqid  start  end  walk` | Walk, e.g. `>1>2<4` (`>` forward, `<` reverse) |

## Notes

- `W` start/end: 0-based, half-open.
- GFF3: 1-based, closed. Convert: `bed_start = gff_start - 1`, `bed_end = gff_end`.
- Minigraph's own output is rGFA (`SN`, `SO`, `SR` tags); Minigraph-Cactus final output is GFA 1.1.
- This is **not** GFA2 (`E`, `O`, `F`, `G` lines are not used).
