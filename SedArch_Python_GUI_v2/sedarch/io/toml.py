# SedArch - stratigraphic forward modelling
# Copyright (C) 2026 Prashant Dhote (pdhoteg@gmail.com)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
# Public License for more details. You should have received a copy of the
# GNU General Public License along with this program (the LICENSE file);
# if not, see <https://www.gnu.org/licenses/>.
"""A small TOML reader (the part of TOML used by SedArch input).

Supported: comments (#), bare and quoted keys, strings ("..." with escapes,
'...' literal), numbers (integer and decimal, with exponent and '_'
separators), booleans, arrays (also over several lines), inline tables
{k = v, ...}, tables [name] and arrays of tables [[name]], also with
dotted names ([a.b], [[a.b]]: sub-tables of table a).
Not supported (an error is reported): dotted keys, dates and times,
multi-line strings, inf and nan.

Numbers keep their text (without '_'), so they are converted by the same
routine as numbers in .grid files and give the same float values.
"""

from __future__ import annotations

STRING, NUMBER, BOOL, ARRAY, TABLE = range(5)
_KIND_NAMES = {STRING: 'a string', NUMBER: 'a number', BOOL: 'true/false',
               ARRAY: 'an array', TABLE: 'a table'}


class Value:
    __slots__ = ('kind', 'text', 'items', 'fields', 'table_array', 'file',
                 'line')

    def __init__(self, kind=TABLE, file='', line=0):
        self.kind = kind
        self.text = ''
        self.items: list[Value] = []
        self.fields: list[tuple[str, Value]] = []  # Table, in file order
        self.table_array = False  # Array made by [[name]] headers
        self.file = file
        self.line = line

    def is_string(self): return self.kind == STRING
    def is_number(self): return self.kind == NUMBER
    def is_bool(self): return self.kind == BOOL
    def is_array(self): return self.kind == ARRAY
    def is_table(self): return self.kind == TABLE

    def find(self, key):
        """Field of a table, None if absent"""
        for k, v in self.fields:
            if k == key:
                return v
        return None

    def where(self):
        return f'{self.file}:{self.line}'

    def kind_name(self):
        return _KIND_NAMES.get(self.kind, '?')


class TomlError(Exception):
    pass


class _Parser:
    def __init__(self, text, name):
        self.s = text
        self.name = name
        self.pos = 0
        self.line = 1

    def fail(self, msg):
        raise TomlError(f'{self.name}:{self.line}: {msg}')

    def at_end(self):
        return self.pos >= len(self.s)

    def peek(self):
        return '' if self.pos >= len(self.s) else self.s[self.pos]

    def expect(self, c):
        if self.peek() != c:
            self.fail(f"expected '{c}'")
        self.pos += 1

    def skip_spaces(self):
        s = self.s
        while self.pos < len(s) and s[self.pos] in ' \t':
            self.pos += 1

    def skip_comment(self):
        if self.peek() == '#':
            while not self.at_end() and self.peek() != '\n':
                self.pos += 1

    def skip_blank_and_comments(self):
        while not self.at_end():
            c = self.peek()
            if c in ' \t\r':
                self.pos += 1
            elif c == '\n':
                self.pos += 1
                self.line += 1
            elif c == '#':
                self.skip_comment()
            else:
                break

    def end_of_line(self):
        self.skip_spaces()
        self.skip_comment()
        if self.peek() == '\r':
            self.pos += 1
        if self.at_end():
            return
        if self.peek() != '\n':
            self.fail('unexpected text after value')
        self.pos += 1
        self.line += 1

    def parse_key(self):
        c = self.peek()
        if c in ('"', "'"):
            return self.parse_string().text
        key = []
        s = self.s
        while self.pos < len(s) and (_isalnum(s[self.pos]) or
                                     s[self.pos] in '_-'):
            key.append(s[self.pos])
            self.pos += 1
        if not key:
            self.fail('key expected')
        return ''.join(key)

    def parse_string(self):
        v = Value(STRING, self.name, self.line)
        q = self.peek()
        self.pos += 1
        s = self.s
        if self.pos + 1 < len(s) and s[self.pos] == q and s[self.pos + 1] == q:
            self.fail('multi-line strings are not supported')
        out = []
        while True:
            if self.at_end() or self.peek() == '\n':
                self.fail('string not closed')
            c = s[self.pos]
            self.pos += 1
            if c == q:
                break
            if c == '\\' and q == '"':
                if self.at_end():
                    self.fail('string not closed')
                e = s[self.pos]
                self.pos += 1
                m = {'n': '\n', 't': '\t', 'r': '\r', '"': '"', '\\': '\\'}
                if e not in m:
                    self.fail(f"unsupported escape '\\{e}'")
                out.append(m[e])
            else:
                out.append(c)
        v.text = ''.join(out)
        return v

    def parse_number(self):
        v = Value(NUMBER, self.name, self.line)
        s = self.s
        t = []
        start = self.pos
        if self.peek() in ('+', '-') and self.peek():
            t.append(s[self.pos])
            self.pos += 1
        digits = point = exp = False
        while not self.at_end():
            c = self.peek()
            if '0' <= c <= '9':
                digits = True
                t.append(c)
            elif c == '_' and digits:
                pass
            elif c == '.' and not point and not exp:
                point = True
                t.append(c)
            elif c in 'eE' and digits and not exp:
                exp = True
                t.append(c)
                if self.pos + 1 < len(s) and s[self.pos + 1] in '+-':
                    self.pos += 1
                    t.append(s[self.pos])
            else:
                break
            self.pos += 1
        if not digits:
            self.pos = start
            self.fail('value expected (number, string, true/false, array '
                      'or {table})')
        if not self.at_end() and (_isalpha(self.peek()) or self.peek() == ':'):
            self.fail('dates, times, inf and nan are not supported')
        v.text = ''.join(t)
        return v

    def parse_value(self):
        c = self.peek()
        if c in ('"', "'"):
            return self.parse_string()
        if c == '[':
            return self.parse_array()
        if c == '{':
            return self.parse_inline_table()
        s = self.s
        if s.startswith('true', self.pos) or s.startswith('false', self.pos):
            v = Value(BOOL, self.name, self.line)
            v.text = 'true' if s.startswith('true', self.pos) else 'false'
            self.pos += len(v.text)
            return v
        return self.parse_number()

    def parse_array(self):
        v = Value(ARRAY, self.name, self.line)
        self.pos += 1
        while True:
            self.skip_blank_and_comments()
            if self.peek() == ']':
                self.pos += 1
                return v
            if self.at_end():
                self.fail('array not closed')
            v.items.append(self.parse_value())
            self.skip_blank_and_comments()
            if self.peek() == ',':
                self.pos += 1
                continue
            if self.peek() == ']':
                self.pos += 1
                return v
            self.fail("',' or ']' expected in array")

    def parse_inline_table(self):
        v = Value(TABLE, self.name, self.line)
        self.pos += 1
        self.skip_spaces()
        if self.peek() == '}':
            self.pos += 1
            return v
        while True:
            self.skip_spaces()
            key = self.parse_key()
            self.skip_spaces()
            if self.peek() == '.':
                self.fail('dotted keys are not supported')
            self.expect('=')
            self.skip_spaces()
            item = self.parse_value()
            if v.find(key) is not None:
                self.fail(f"key '{key}' defined twice")
            v.fields.append((key, item))
            self.skip_spaces()
            if self.peek() == ',':
                self.pos += 1
                continue
            if self.peek() == '}':
                self.pos += 1
                return v
            self.fail("',' or '}' expected in inline table")

    def parse(self):
        root = Value(TABLE, self.name, 1)
        current = root
        implicit = set()  # ids of tables made only by sub-table headers
        s = self.s
        while True:
            self.skip_blank_and_comments()
            if self.at_end():
                break
            if self.peek() == '[':
                is_array = self.pos + 1 < len(s) and s[self.pos + 1] == '['
                self.pos += 2 if is_array else 1
                self.skip_spaces()
                hline = self.line
                names = [self.parse_key()]
                self.skip_spaces()
                while self.peek() == '.':  # [a.b]: sub-table b of table a
                    self.pos += 1
                    self.skip_spaces()
                    names.append(self.parse_key())
                    self.skip_spaces()
                self.expect(']')
                if is_array:
                    self.expect(']')
                self.end_of_line()
                parent = root
                for i, part in enumerate(names[:-1]):
                    sub = parent.find(part)
                    if sub is None:  # made by the sub-table header
                        sub = Value(TABLE, self.name, hline)
                        implicit.add(id(sub))
                        parent.fields.append((part, sub))
                    elif sub.is_array() and sub.table_array:
                        sub = sub.items[-1]  # the last [[part]]
                    elif not sub.is_table():
                        self.fail(f"'{'.'.join(names[:i + 1])}' is not a "
                                  'table')
                    parent = sub
                name = names[-1]
                full = '.'.join(names)
                existing = parent.find(name)
                if is_array:
                    if existing is not None and not (existing.is_array() and
                                                     existing.table_array):
                        self.fail(f"'{full}' defined twice")
                    if existing is None:
                        existing = Value(ARRAY, self.name, hline)
                        existing.table_array = True
                        parent.fields.append((name, existing))
                    tab = Value(TABLE, self.name, hline)
                    existing.items.append(tab)
                    current = tab
                else:
                    if existing is not None and existing.is_table() and \
                            id(existing) in implicit:
                        implicit.discard(id(existing))  # now defined
                        current = existing
                        continue
                    if existing is not None:
                        self.fail(f'table [{full}] defined twice')
                    tab = Value(TABLE, self.name, hline)
                    parent.fields.append((name, tab))
                    current = tab
                continue
            kline = self.line
            key = self.parse_key()
            self.skip_spaces()
            if self.peek() == '.':
                self.fail('dotted keys are not supported')
            self.expect('=')
            self.skip_spaces()
            val = self.parse_value()
            self.end_of_line()
            if current.find(key) is not None:
                self.line = kline
                self.fail(f"key '{key}' defined twice")
            current.fields.append((key, val))
        return root


def _isalnum(c):
    return c.isascii() and c.isalnum()


def _isalpha(c):
    return c.isascii() and c.isalpha()


def parse_text(text: str, name: str) -> Value:
    """Read TOML text (name is used in messages). Raises TomlError."""
    return _Parser(text, name).parse()


def parse_file(path: str) -> Value:
    """Read a TOML file into a table. Raises TomlError."""
    try:
        with open(path, 'rb') as f:
            data = f.read()
    except OSError:
        raise TomlError(f"unable to open '{path}'")
    return parse_text(data.decode('latin-1'), path)
