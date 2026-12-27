#!/usr/bin/env python3
"""Export redacted pc-trace/1 trajectory (trace/events.jsonl) from real session transcript."""
import json
import os
import re
import sys
from pathlib import Path

assert __debug__ and sys.flags.optimize == 0, "Refusing python -O optimized mode"


def build_patterns():
    user = os.environ.get("USER", "")
    p_sc = "/" + "pscratch"
    p_gh = "/" + "global/homes"
    pats = [
        (re.compile(re.escape(p_sc) + r"/sd/[a-z]/[A-Za-z0-9_-]+/physics-commons/gradeB_100/PC-1289"), "<WORKDIR>"),
        (re.compile(re.escape(p_sc) + r"/sd/[a-z]/[A-Za-z0-9_-]+"), "<SCRATCH>"),
        (re.compile(re.escape(p_sc)), "<SCRATCH_ROOT>"),
        (re.compile(re.escape(p_gh) + r"/[a-z]/[A-Za-z0-9_-]+"), "<HOME>"),
        (re.compile(re.escape(p_gh)), "<HOME_ROOT>"),
        (re.compile(r"\blogin\d+\b"), "<LOGIN>"),
        (re.compile(r"\bnid\d+\b"), "<NODE>"),
        (re.compile(r"gh[pousr]_[A-Za-z0-9_]{10,}"), "<GH_TOKEN>"),
        (re.compile(r"github_pat_[A-Za-z0-9_]{10,}"), "<GH_PAT>"),
        (re.compile(r"AIza[0-9A-Za-z_-]{15,}"), "<API_KEY>"),
        (re.compile(r"sk-[0-9A-Za-z_-]{15,}"), "<API_KEY>"),
        (re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}"), "<EMAIL>"),
    ]
    if user:
        pats.insert(5, (re.compile(re.escape(user)), "<USER>"))
    return pats


REDACT_PATS = build_patterns()


def redact(text: str, max_len: int = 1200):
    if not isinstance(text, str):
        text = json.dumps(text, ensure_ascii=False)
    for pat, rep in REDACT_PATS:
        text = pat.sub(rep, text)
    truncated = False
    if len(text) > max_len:
        text = text[:max_len] + " ...[redacted-truncated]"
        truncated = True
    return text, truncated


def main():
    transcript = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    events = []
    idx = 0
    for line in transcript.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
        except Exception:
            continue
        ts = rec.get("timestamp") or rec.get("created_at") or rec.get("time") or ""
        t_kind = rec.get("type") or rec.get("role") or ""
        if "tool_calls" in rec and rec["tool_calls"]:
            for tc in rec["tool_calls"]:
                fn = tc.get("function", tc)
                name = fn.get("name", tc.get("name", "tool"))
                args = fn.get("arguments", tc.get("args", tc.get("input", "")))
                args_r, trunc = redact(args if isinstance(args, str) else json.dumps(args, ensure_ascii=False), 800)
                idx += 1
                events.append({
                    "seq": idx,
                    "schema": "pc-trace/1",
                    "ts": str(ts),
                    "kind": "tool_call",
                    "tool": str(name),
                    "input": args_r,
                    "truncated": trunc,
                })
        elif t_kind in ("GENERIC", "tool", "tool_result", "function_response") or "tool_result" in rec or "output" in rec:
            name = rec.get("name") or rec.get("tool") or rec.get("tool_name") or t_kind or "tool"
            out_val = rec.get("output") if "output" in rec else (rec.get("content") or rec.get("result") or "")
            out_r, trunc = redact(out_val, 1000)
            idx += 1
            ev = {
                "seq": idx,
                "schema": "pc-trace/1",
                "ts": str(ts),
                "step_index": rec.get("step_index"),
                "kind": "tool_result",
                "tool": str(name),
                "output": out_r,
                "truncated": trunc or bool(rec.get("truncated_fields")),
            }
            if "exit_code" in rec:
                ev["exit_code"] = rec["exit_code"]
            events.append(ev)
        elif rec.get("step_type") in ("RUN_COMMAND", "VIEW_FILE", "WRITE_TO_FILE", "EDIT_FILE", "SEARCH_WEB"):
            name = rec.get("step_type")
            content_r, trunc = redact(rec.get("summary") or rec.get("command") or rec.get("content") or "", 800)
            idx += 1
            events.append({
                "seq": idx,
                "schema": "pc-trace/1",
                "ts": str(ts),
                "kind": "tool_event",
                "tool": str(name),
                "summary": content_r,
                "truncated": trunc or bool(rec.get("truncated_fields")),
            })
    out_path.write_text("\n".join(json.dumps(e, ensure_ascii=False) for e in events) + "\n", encoding="utf-8")
    print(f"WROTE {out_path} with {len(events)} redacted pc-trace/1 events")


if __name__ == "__main__":
    main()
