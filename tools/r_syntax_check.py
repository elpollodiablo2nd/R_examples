#!/usr/bin/env python3
"""Static syntax checker for the R subset used in this project.

Tokenizes and parses every .R file with a recursive-descent parser
(if/for/while/repeat/function blocks, assignments, calls, indexing,
infix operators with R precedence), then cross-checks that every called
function is either a known base R function or defined in the project.

Usage: python3 tools/r_syntax_check.py [file.R ...]
Exits non-zero on any parse error or undefined call.
"""
import os
import re
import sys

KEYWORDS = {"if", "else", "for", "while", "repeat", "function", "break",
            "next", "in", "TRUE", "FALSE", "NULL", "NA", "Inf", "NaN"}

BASE_FUNCS = {
    "c", "list", "data.frame", "matrix", "character", "numeric", "integer",
    "logical", "vector", "names", "length", "nchar", "paste", "sprintf",
    "strsplit", "table", "factor", "as.integer", "sum", "mean", "max", "min",
    "round", "abs", "any", "all", "setdiff", "match", "seq", "seq_len",
    "vapply", "sapply", "lapply", "do.call", "rbind", "cbind", "trimws",
    "toupper", "tolower", "read.csv", "write.csv", "file.exists",
    "file.remove", "file.path", "dir.create", "tempdir", "getwd", "setwd",
    "dirname", "normalizePath", "source", "options", "stop", "print", "cat",
    "readline", "interactive", "commandArgs", "grep", "sub", "requireNamespace",
    "match.arg", "isTRUE", "inherits", "tryCatch", "conditionMessage",
    "return", "invisible", "rm", "nrow", "ncol", "is.character", "is.na",
    "unique", "plot", "barplot", "abline", "text", "points", "lines",
    "is.null", "missing", "as.numeric", "paste0", "t",
}

MULTI_OPS = ["<<-", "->>", "<-", "->", "==", "!=", "<=", ">=", "&&", "||",
             "::", ":::", "[[", "]]"]
SINGLE_OPS = set("+-*/^(){}[],$:;=!<>~@&|")


def tokenize(src):
    toks = []
    i, n = 0, len(src)
    while i < n:
        ch = src[i]
        if ch in " \t\r\n":
            i += 1
            continue
        if ch == "#":
            j = src.find("\n", i)
            i = n if j < 0 else j
            continue
        if ch in "\"'":
            q = ch
            j = i + 1
            buf = []
            while j < n and src[j] != q:
                if src[j] == "\\" and j + 1 < n:
                    buf.append(src[j + 1])
                    j += 2
                else:
                    buf.append(src[j])
                    j += 1
            if j >= n:
                raise SyntaxError("unterminated string at offset %d" % i)
            toks.append(("STRING", "".join(buf)))
            i = j + 1
            continue
        if ch.isdigit() or (ch == "." and i + 1 < n and src[i + 1].isdigit()):
            m = re.match(r"\d*\.?\d+([eE][+-]?\d+)?", src[i:])
            toks.append(("NUMBER", m.group(0)))
            i += m.end()
            continue
        if ch == "%":
            m = re.match(r"%[^%\n]*%", src[i:])
            if not m:
                raise SyntaxError("bad %% operator at offset %d" % i)
            toks.append(("OP", m.group(0)))
            i += m.end()
            continue
        if ch.isalpha() or ch in "._":
            m = re.match(r"[A-Za-z.][A-Za-z0-9._]*", src[i:])
            toks.append(("IDENT", m.group(0)))
            i += m.end()
            continue
        for op in MULTI_OPS:
            if src.startswith(op, i):
                toks.append(("OP", op))
                i += len(op)
                break
        else:
            if ch in SINGLE_OPS:
                toks.append(("OP", ch))
                i += 1
            else:
                raise SyntaxError("unexpected char %r at offset %d" % (ch, i))
    toks.append(("EOF", ""))
    return toks


class Parser:
    def __init__(self, toks):
        self.toks = toks
        self.i = 0

    def peek(self, k=0):
        return self.toks[min(self.i + k, len(self.toks) - 1)]

    def next(self):
        t = self.toks[self.i]
        if t[0] != "EOF":
            self.i += 1
        return t

    def expect_op(self, val):
        t = self.next()
        if t != ("OP", val):
            raise SyntaxError("expected %r, got %r (token #%d)" % (val, t[1], self.i))

    def parse_program(self):
        while self.peek()[0] != "EOF":
            if self.peek() == ("OP", ";"):
                self.next()
                continue
            self.expr()

    def expr(self):
        t = self.peek()
        if t[0] == "IDENT" and t[1] in ("if", "for", "while", "repeat", "function", "break", "next"):
            return self.statement()
        if t == ("OP", "{"):
            return self.block()
        return self.assign()

    def assign(self):
        self.or_()
        t = self.peek()
        if t[0] == "OP" and t[1] in ("<-", "<<-", "=", "->", "->>"):
            self.next()
            self.expr()

    def statement(self):
        kw = self.next()[1]
        if kw == "if":
            self.expect_op("(")
            self.expr()
            self.expect_op(")")
            self.expr()
            if self.peek() == ("IDENT", "else"):
                self.next()
                self.expr()
        elif kw == "for":
            self.expect_op("(")
            t = self.next()
            if t[0] != "IDENT":
                raise SyntaxError("for loop variable expected, got %r" % (t[1],))
            t = self.next()
            if t != ("IDENT", "in"):
                raise SyntaxError("expected 'in' in for loop, got %r" % (t[1],))
            self.expr()
            self.expect_op(")")
            self.expr()
        elif kw == "while":
            self.expect_op("(")
            self.expr()
            self.expect_op(")")
            self.expr()
        elif kw == "repeat":
            self.expr()
        elif kw == "function":
            self.expect_op("(")
            self.params()
            self.expect_op(")")
            self.expr()
        elif kw in ("break", "next"):
            pass

    def params(self):
        if self.peek() == ("OP", ")"):
            return
        while True:
            t = self.next()
            if not (t[0] == "IDENT" or t[1] == "..."):
                raise SyntaxError("bad parameter %r" % (t[1],))
            if self.peek() == ("OP", "="):
                self.next()
                self.expr()
            if self.peek() == ("OP", ","):
                self.next()
                if self.peek() == ("OP", ")"):
                    return
                continue
            return

    def block(self):
        self.expect_op("{")
        while self.peek() not in (("OP", "}"), ("EOF", "")):
            if self.peek() == ("OP", ";"):
                self.next()
                continue
            self.expr()
        self.expect_op("}")

    def arglist(self, closer):
        if self.peek() == ("OP", closer):
            return
        while True:
            if self.peek() == ("OP", ","):
                self.next()
                if self.peek() == ("OP", closer):
                    return
                continue
            if self.peek()[0] == "IDENT" and self.peek(1) == ("OP", "="):
                self.next()
                self.next()
                self.expr()
            else:
                self.expr()
            if self.peek() == ("OP", ","):
                self.next()
                if self.peek() == ("OP", closer):
                    return
                continue
            return

    LEVELS = [["||"], ["&&"], ["|"], ["&"],
              ["==", "!=", "<", ">", "<=", ">="], ["+", "-"], ["*", "/"],
              None, [":"], ["^"]]

    def or_(self):
        return self.binary(0)

    def binary(self, lvl):
        if lvl >= len(self.LEVELS):
            return self.unary()
        ops = self.LEVELS[lvl]
        left = self.binary(lvl + 1)
        while True:
            t = self.peek()
            is_op = t[0] == "OP" and (
                (ops is not None and t[1] in ops) or
                (ops is None and t[1].startswith("%") and t[1].endswith("%")))
            if not is_op:
                return left
            self.next()
            if t[1] == "^":
                self.binary(lvl)
            else:
                self.binary(lvl + 1)
            left = left

    def unary(self):
        t = self.peek()
        if t[0] == "IDENT" and t[1] in ("if", "for", "while", "repeat", "function"):
            return self.statement()
        if t[0] == "OP" and t[1] in ("-", "+", "!", "~"):
            self.next()
            return self.unary()
        return self.postfix()

    def postfix(self):
        e = self.primary()
        while True:
            t = self.peek()
            if t == ("OP", "("):
                self.next()
                self.arglist(")")
                self.expect_op(")")
            elif t == ("OP", "["):
                self.next()
                self.arglist("]")
                self.expect_op("]")
            elif t == ("OP", "[["):
                self.next()
                self.arglist("]]")
                self.expect_op("]]")
            elif t == ("OP", "$"):
                self.next()
                nt = self.next()
                if nt[0] != "IDENT":
                    raise SyntaxError("expected name after $, got %r" % (nt[1],))
            elif t[0] == "OP" and t[1] in ("::", ":::"):
                self.next()
                nt = self.next()
                if nt[0] != "IDENT":
                    raise SyntaxError("expected name after %s, got %r" % (t[1], nt[1]))
            else:
                return e

    def primary(self):
        t = self.next()
        if t[0] in ("NUMBER", "STRING"):
            return t
        if t[0] == "IDENT" and (t[1] not in KEYWORDS or t[1] in ("TRUE", "FALSE", "NULL", "NA", "Inf", "NaN", "...")):
            return t
        if t == ("OP", "("):
            self.expr()
            self.expect_op(")")
            return t
        raise SyntaxError("unexpected token %r (token #%d)" % (t[1], self.i))


def defined_names(toks):
    names = set()
    for i, t in enumerate(toks):
        if t[0] == "IDENT" and i + 1 < len(toks) and toks[i + 1] in (("OP", "<-"), ("OP", "<<-")):
            names.add(t[1])
    return names


def called_names(toks):
    names = set()
    for i, t in enumerate(toks):
        if t[0] == "IDENT" and t[1] not in KEYWORDS and i + 1 < len(toks) \
                and toks[i + 1] == ("OP", "(") and (i == 0 or toks[i - 1] != ("OP", "::") and toks[i - 1] != ("OP", ":::")):
            names.add(t[1])
    return names


def main():
    files = sys.argv[1:]
    if not files:
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        files = []
        for base, _, names in os.walk(root):
            if os.sep + ".git" in base:
                continue
            for nm in sorted(names):
                if nm.endswith(".R"):
                    files.append(os.path.join(base, nm))
    all_defined = set()
    parsed = {}
    for f in sorted(files):
        src = open(f).read()
        toks = tokenize(src)
        Parser(toks).parse_program()
        parsed[f] = toks
        all_defined |= defined_names(toks)
        print("PARSE OK   %s" % f)
    all_defined |= BASE_FUNCS
    problems = []
    for f, toks in parsed.items():
        for call in sorted(called_names(toks)):
            if call not in all_defined:
                problems.append("%s: call to undefined function %r" % (f, call))
    if problems:
        for p in problems:
            print("UNDEFINED  " + p)
        sys.exit(1)
    print("SYMBOLS OK all called functions are base R or project-defined")


if __name__ == "__main__":
    main()
