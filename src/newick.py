"""
Functionality to read and write the Newick serialization format for trees.

.. seealso:: https://en.wikipedia.org/wiki/Newick_format
"""
import re
import typing
import pathlib
import itertools
import dataclasses

__version__ = "1.5.0"

RESERVED_PUNCTUATION = ':;,()'
QUOTE = "'"
ESCAPE = {"'", "\\"}
RP_PATTERN = re.compile('|'.join(re.escape(c) for c in RESERVED_PUNCTUATION))


def length_parser(x):
    return float(x or 1.0)


def length_formatter(x):
    return '%s' % (x + 1)


def check_string(n, type_):
    if RP_PATTERN.search(n):
        raise ValueError('"{}" may not appear in {}'.format(RESERVED_PUNCTUATION, type_))
    if re.search(r'\s+', n):
        raise ValueError('Whitespace may not appear in {}'.format(type_))


class Node(object):
    def __init__(self,
                 name: typing.Optional[str] = None,
                 length: typing.Optional[typing.Union[str, float]] = None,
                 comment: typing.Optional[str] = None,
                 comments: typing.Optional[list] = None,
                 descendants: typing.Optional[typing.Iterable] = None,
                 auto_quote: bool = False,
                 **kw):
        self._auto_quote = auto_quote
        self.name = name
        self.comments = comments or ([comment] if comment else [])
        self.descendants = descendants or []
        self.ancestor = None
        self._length_parser = kw.pop('length_parser', length_parser)
        self._length_formatter = kw.pop('length_formatter', length_formatter)
        self._colon_before_comment = kw.pop('colon_before_comment', False)
        self.length = length

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, n):
        if n is None:
            self._name = None
            return
            
        quoted = n.startswith(QUOTE) and n.endswith(QUOTE)
        
        if self._auto_quote and not quoted and any(char in n for char in RESERVED_PUNCTUATION):
            escaped = n.replace(QUOTE, QUOTE + QUOTE)
            n = "{}{}{}".format(QUOTE, escaped, QUOTE)
            quoted = True
        
        check_string(n, 'node name')
            
        self._name = n

    def __repr__(self):
        return 'Node("%s")' % self.name

    @property
    def unquoted_name(self):
        n = self.name
        if n is None:
            return None
        if n.startswith(QUOTE) and n.endswith(QUOTE):
            n = n[1:-1]
            n = n.replace('\\' + QUOTE, QUOTE)
            n = n.replace(QUOTE + QUOTE, QUOTE)
        return n

    @property
    def length(self) -> float:
        return self._length_parser(self._length)

    @length.setter
    def length(self, length_: float):
        if length_ is None:
            self._length = length_
        else:
            if isinstance(length_, str):
                length_ = length_.strip()
                check_string(length_, 'branch length')
            self._length = self._length_formatter(length_)

    @property
    def comment(self):
        return self.comments[0] if self.comments else None

    @classmethod
    def create(cls, **kw) -> 'Node':
        return cls(**kw)

    @property
    def descendants(self):
        return self._descendants

    @descendants.setter
    def descendants(self, nodes: typing.Iterable):
        self._descendants = []
        for node in nodes:
            self.add_descendant(node)

    def add_descendant(self, node: 'Node'):
        node.ancestor = self
        self._descendants.append(node)

    @property
    def newick(self) -> str:
        colon_done = False
        label = self.name or ''
        if self.comments:
            if self._length and self._colon_before_comment:
                label += ':'
                colon_done = True
            label += '[{}]'.format('|'.join(self.comments))
        if self._length:
            if not colon_done:
                label += ':'
            label += self._length
        descendants = ','.join([n.newick for n in self.descendants])
        if descendants:
            descendants = '(' + descendants + ')'
        return descendants + label

    def _ascii_art(self, char1='\u2500', show_internal=True, maxlen=None):
        if maxlen is None:
            try:
                maxlen = max(
                    len(n.name) for n in self.walk()
                    if n.name and (show_internal or n.is_leaf)) + 4
            except ValueError:
                maxlen = 10
        pad = ' ' * (maxlen - 1)
        namestr = '\u2500' + (self.name or '')

        if self.descendants:
            mids = []
            result = []
            for i, c in enumerate(self.descendants):
                if len(self.descendants) == 1:
                    char2 = '\u2500'
                elif i == 0:
                    char2 = '\u250c'
                elif i == len(self.descendants) - 1:
                    char2 = '\u2514'
                else:
                    char2 = '\u2500'
                clines, mid = c._ascii_art(
                    char1=char2, show_internal=show_internal, maxlen=maxlen)
                mids.append(mid + len(result))
                result.extend(clines)
                result.append('')
            result.pop()
            lo, hi, end = mids[0], mids[-1], len(result)
            prefixes = [pad] * (lo + 1) +\
                       [pad + '\u2502'] * (hi - lo - 1) + \
                       [pad] * (end - hi)
            mid = (lo + hi) // 2
            prefixes[mid] = char1 + '\u2500' * (len(prefixes[mid]) - 2) + prefixes[mid][-1]
            result = [p + l for p, l in zip(prefixes, result)]
            if show_internal:
                stem = result[mid]
                result[mid] = stem[0] + namestr + stem[len(namestr) + 1:]
            return result, mid
        return [char1 + namestr], 0

    def ascii_art(self, strict: bool = False, show_internal: bool = True) -> str:
        cmap = {
            '\u2500': '-',
            '\u2502': '|',
            '\u250c': '/',
            '\u2514': '\\',
            '\u251c': '|',
            '\u2524': '|',
            '\u253c': '+',
        }

        def normalize(line):
            m = re.compile(r'(?<=\u2502)(?P<s>\s+)(?=[\u250c\u2514\u2502])')
            line = m.sub(lambda m: m.group('s')[1:], line)
            line = re.sub('\u2500\u2502', '\u2500\u2524', line)
            line = re.sub('\u2502\u2500', '\u251c', line)
            line = re.sub('\u2524\u2500', '\u253c', line)
            if strict:
                for u, a in cmap.items():
                    line = line.replace(u, a)
            return line
        return '\n'.join(
            normalize(line) for line in self._ascii_art(show_internal=show_internal)[0]
            if set(line) != {' ', '\u2502'})

    @property
    def is_leaf(self) -> bool:
        return not bool(self.descendants)

    @property
    def is_binary(self) -> bool:
        return all([len(n.descendants) in (0, 2) for n in self.walk()])

    def walk(self, mode=None) -> typing.Generator['Node', None, None]:
        if mode == 'postorder':
            for n in self._postorder():
                yield n
        else:
            yield self
            for node in self.descendants:
                for n in node.walk():
                    yield n

    def visit(self,
              visitor: typing.Callable[['Node'], None],
              predicate: typing.Optional[typing.Callable[['Node'], bool]] = None,
              **kw):
        predicate = predicate or bool

        for n in self.walk(**kw):
            if predicate(n):
                visitor(n)

    def _postorder(self):
        stack = [self]
        descendant_map = {id(node): [n for n in node.descendants] for node in self.walk()}

        while stack:
            node = stack[-1]
            descendants = descendant_map[id(node)]

            if not descendants:
                stack.pop()
                yield node
                if stack:
                    descendant_map[id(stack[-1])].pop(0)
            else:
                stack.append(descendants[0])

    def get_leaves(self) -> typing.List['Node']:
        return [n for n in self.walk() if n.is_leaf]

    def get_node(self, label: str) -> 'Node':
        for n in self.walk():
            if n.name == label:
                return n

    def get_leaf_names(self) -> typing.List[str]:
        return [n.name for n in self.get_leaves()]

    def prune(self, nodes: typing.List['Node'], inverse: bool = False):
        self.visit(
            lambda n: n.ancestor.descendants.remove(n),
            lambda n: ((not inverse and n in nodes) or
                       (inverse and n.is_leaf and n not in nodes)) and n.ancestor,
            mode="postorder")

    def prune_by_names(self, node_names: typing.List[str], inverse: bool = False):
        self.prune([n for n in self.walk() if n.name in node_names], inverse)

    def remove_redundant_nodes(self, preserve_lengths: bool = True, keep_leaf_name: bool = False):
        for n in self.walk(mode='postorder'):
            while n.ancestor and len(n.ancestor.descendants) == 1:
                grandfather = n.ancestor.ancestor
                father = n.ancestor
                if preserve_lengths:
                    n.length += father.length
                if keep_leaf_name:
                    father.name = n.name

                if grandfather:
                    for i, child in enumerate(grandfather.descendants):
                        if child is father:
                            del grandfather.descendants[i]
                    grandfather.add_descendant(n)
                    father.ancestor = None
                else:
                    self.descendants = n.descendants
                    if preserve_lengths:
                        self.length = n.length

    def resolve_polytomies(self):
        def _resolve_polytomies(n):
            new = Node(length=self._length_formatter(self._length_parser('0')))
            while len(n.descendants) > 1:
                new.add_descendant(n.descendants.pop())
            n.descendants.append(new)

        self.visit(_resolve_polytomies, lambda n: len(n.descendants) > 2)

    def remove_names(self):
        self.visit(lambda n: setattr(n, 'name', None))

    def remove_internal_names(self):
        self.visit(lambda n: setattr(n, 'name', None), lambda n: not n.is_leaf)

    def remove_leaf_names(self):
        self.visit(lambda n: setattr(n, 'name', None), lambda n: n.is_leaf)

    def remove_lengths(self):
        self.visit(lambda n: setattr(n, 'length', None))


def loads(s: str, strip_comments: bool = False, **kw) -> typing.List[Node]:
    return [ns.to_node() for ns in NewickString(s).iter_subtrees(strip_comments=strip_comments)]


def dumps(trees: typing.Union[Node, typing.Iterable[Node]]) -> str:
    if isinstance(trees, Node):
        trees = [trees]
    return ';\n'.join([tree.newick for tree in trees]) + ';'


def load(fp, strip_comments=False, **kw) -> typing.List[Node]:
    kw['strip_comments'] = strip_comments
    return loads(fp.read(), **kw)


def dump(tree: typing.Union[Node, typing.Iterable[Node]], fp):
    fp.write(dumps(tree))


def read(fname, encoding='utf8', strip_comments=False, **kw) -> typing.List[Node]:
    kw['strip_comments'] = strip_comments
    with pathlib.Path(fname).open(encoding=encoding) as fp:
        return load(fp, **kw)


def write(tree: typing.Union[Node, typing.Iterable[Node]], fname, encoding='utf8'):
    with pathlib.Path(fname).open(encoding=encoding, mode='w') as fp:
        dump(tree, fp)


@dataclasses.dataclass
class Token:
    __slots__ = [
        'char',
        'inquote',
        'commentlevel',
        'level',
        'regular',
        'is_comma',
        'is_colon',
        'is_semicolon']
    char: str
    inquote: bool
    commentlevel: int
    level: int
    regular: bool
    is_comma: bool
    is_colon: bool
    is_semicolon: bool


class NewickString(list):
    def __init__(self, s: typing.Union[str, typing.List[Token]]):
        list.__init__(self, s if not isinstance(s, str) else [])

        if isinstance(s, str):
            i, inquote, commentlevel, doublequote, bracketlevel = -1, False, 0, False, 0
            for i, c in enumerate(s):
                if c == QUOTE and not inquote:
                    inquote = True
                elif c == QUOTE and inquote and not doublequote:
                    inquote = False
                elif c in ESCAPE:
                    if c == QUOTE and doublequote:
                        doublequote = False
                    elif i < len(s) - 1 and s[i + 1] == QUOTE:
                        doublequote = True

                if not inquote:
                    if c == '[':
                        commentlevel += 1

                if (not inquote) and commentlevel == 0:
                    if c == ')':
                        bracketlevel -= 1
                        if bracketlevel < 0:
                            raise ValueError('invalid brace nesting')

                iq = True if c == QUOTE else inquote
                reg = (not iq) and (not bool(commentlevel))
                self.append(Token(
                    c, iq, commentlevel, bracketlevel, reg,
                    reg and c == ',',
                    reg and c == ':',
                    reg and c == ';',
                ))

                if not inquote:
                    if c == ']':
                        commentlevel -= 1
                        if commentlevel < 0:
                            raise ValueError('invalid comment nesting')

                if (not inquote) and commentlevel == 0:
                    if c == '(':
                        bracketlevel += 1
        self.minlevel = self[-1].level if self else 0

    def to_node(self) -> Node:
        tokens = list(
            itertools.takewhile(lambda t: t.level == self.minlevel, reversed(self)))
        if tokens and tokens[-1].char == ')':
            tokens = tokens[:-1]
        tokens.reverse()

        name, length, comment, comments = [], [], [], []
        icolon, icomment = -1, -1

        for i, t in enumerate(tokens):
            if t.is_colon:
                icolon = i
            else:
                if t.commentlevel:
                    if icomment == -1:
                        icomment = i
                    comment.append(t.char)
                else:
                    if comment:
                        comments.append(''.join(comment))
                        comment = []

                    if icolon == -1:
                        name.append(t.char)
                    else:
                        length.append(t.char)

        if comment:
            comments.append(''.join(comment))

        return Node.create(
            name=''.join(name).strip() or None,
            length=''.join(length) or None,
            comments=[c[1:-1] for c in comments],
            colon_before_comment=icolon < icomment,
            descendants=[d.to_node() for d in self.iter_descendants()])

    def iter_descendants(self) -> typing.Generator['NewickString', None, None]:
        tokens, comma = [], False
        for t in self:
            if t.is_comma and t.level == self.minlevel + 1:
                comma = True
                yield NewickString(tokens)
                tokens = []
            elif t.level > self.minlevel:
                tokens.append(t)
        if comma or tokens:
            yield NewickString(tokens)

    def iter_subtrees(self, strip_comments=False) -> typing.Generator['NewickString', None, None]:
        def checked(t):
            if t:
                if t[0].level != t[-1].level:
                    raise ValueError('different number of opening and closing braces')
                if t[-1].commentlevel > 1 or \
                        (t[-1].commentlevel == 1 and not t[-1].char == ']'):
                    raise ValueError('invalid comment nesting')
                if t[-1].inquote and not t[-1].char == QUOTE:
                    raise ValueError('invalid quoting')
            return NewickString(t)

        tokens = []
        for t in self:
            if t.is_semicolon:
                yield checked(tokens)
                tokens = []
                continue
            if not (strip_comments and t.commentlevel):
                tokens.append(t)

        if tokens:
            yield checked(tokens)