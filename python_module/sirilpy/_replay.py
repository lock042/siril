# Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
# Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
# Reference site is https://siril.org
# SPDX-License-Identifier: GPL-3.0-or-later
"""
The command line that gives the values of a script's arguments again, for
SirilInterface.record_replay_args().
"""

import argparse
import contextlib
import enum
import io
from .translations import _


class NotRepeatable(Exception):
    """No command line was found that gives these values."""


def _is_list(value):
    return isinstance(value, (list, tuple)) or \
        (hasattr(value, "tolist") and getattr(value, "ndim", 0) > 0)


def _same(a, b):
    """Whether two values mean the same.  A script with a window may have its
    values from there: 1 for 1.0, or a text for a path."""
    if a is None or b is None:
        return a is b
    if _is_list(a) or _is_list(b):
        return _is_list(a) and _is_list(b) and len(a) == len(b) and \
            all(_same(x, y) for x, y in zip(a, b))
    try:
        if bool(a == b):
            return True
    except Exception: # pylint: disable=broad-except
        pass
    return str(a) == str(b)


def _all_actions(parser):
    """The actions of the parser and of its sub-commands"""
    for action in parser._actions:
        yield action
        if isinstance(action, argparse._SubParsersAction):
            for sub in action.choices.values():
                yield from _all_actions(sub)


def _known_names(parser):
    names = {action.dest for action in _all_actions(parser)} | set(parser._defaults)
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for sub in action.choices.values():
                names |= _known_names(sub)
    return names - {argparse.SUPPRESS}


def _default(parser, action):
    """The value of an argument that is not given"""
    default = action.default
    if isinstance(default, str) and action.nargs != 0:
        try:
            return parser._get_value(action, default)
        except Exception: # pylint: disable=broad-except
            pass
    return default


def _token(parser, action, value):
    """The text from which the type of the argument makes this value"""
    if value is None:
        raise NotRepeatable
    texts = [str(value)]
    if isinstance(value, enum.Enum):
        texts = [str(value.value), value.name, str(value)]
    elif value is False:
        texts.append("")    # what the type bool takes as no
    for text in texts:
        try:
            if _same(parser._get_value(action, text), value):
                break
        except Exception: # pylint: disable=broad-except
            continue
    else:
        raise NotRepeatable
    if "\0" in text:
        raise NotRepeatable
    text.encode("utf-8")
    return text


def _with_flag(parser, action, value):
    """An option with its value or values"""
    flag = action.option_strings[0]
    if action.nargs == "?" and _same(value, action.const):
        return [flag]
    if action.nargs is None or action.nargs == "?":
        text = _token(parser, action, value)
        special = parser.prefix_chars + (parser.fromfile_prefix_chars or "")
        # this form keeps a text with such a sign apart from an option
        return [f"{flag}={text}"] if text and text[0] in special else [flag, text]
    if not _is_list(value):
        raise NotRepeatable
    return [flag] + [_token(parser, action, v) for v in value]


def _collected(parser, actions, value):
    """A list to which several options, or one several times, add"""
    start = actions[0].default
    start = list(start) if _is_list(start) else []
    if value is None:
        return []
    if not _is_list(value) or not _same(list(value)[:len(start)], start):
        raise NotRepeatable
    argv = []
    for element in list(value)[len(start):]:
        for action in actions:
            if isinstance(action, argparse._AppendConstAction):
                if _same(element, action.const):
                    argv.append(action.option_strings[0])
                    break
            elif isinstance(action, argparse._ExtendAction):
                argv += [action.option_strings[0], _token(parser, action, element)]
                break
            else:
                argv += _with_flag(parser, action, element)
                break
        else:
            raise NotRepeatable
    return argv


def _option(parser, action, value):
    """One option with this value.  Empty if it is not needed for it."""
    flag = action.option_strings[0]
    if isinstance(action, argparse._CountAction):
        return [flag] * (int(value or 0) - int(action.default or 0))
    if isinstance(action, argparse.BooleanOptionalAction):
        if value is None:
            return []
        negative = [f for f in action.option_strings if f.startswith("--no-")]
        positive = [f for f in action.option_strings if f not in negative]
        return [positive[0] if value else negative[0]]
    if action.nargs == 0:   # a switch or a constant
        return [flag] if _same(value, getattr(action, "const", None)) else []
    if value is None:
        return []
    return _with_flag(parser, action, value)


def _build(parser, values, sparse, options_first):
    exclusive = {id(a) for group in parser._mutually_exclusive_groups
                 for a in group._group_actions}
    options, positionals, command = [], [], []
    done = set()
    for action in parser._actions:
        dest = action.dest
        if isinstance(action, argparse._SubParsersAction):
            name = values.get(dest)
            if name is not None:
                command = [str(name)] + _build(action.choices[name], values, sparse, options_first)
            continue
        if dest == argparse.SUPPRESS or dest not in values or dest in done or \
                isinstance(action, (argparse._HelpAction, argparse._VersionAction)):
            continue
        value = values[dest]
        if (sparse or id(action) in exclusive) and _same(value, _default(parser, action)):
            continue
        if not action.option_strings:
            if value is None:
                continue
            if action.nargs is None or action.nargs == "?":
                positionals.append(_token(parser, action, value))
            elif _is_list(value):
                positionals += [_token(parser, action, v) for v in value]
            else:
                raise NotRepeatable
            continue
        if isinstance(action, (argparse._AppendAction, argparse._AppendConstAction)):
            same_list = [a for a in parser._actions if a.dest == dest and a.option_strings]
            options += _collected(parser, same_list, value)
            done.add(dest)
            continue
        part = _option(parser, action, value)
        if part:
            options += part
            done.add(dest)
    if options_first:
        return options + (["--"] + positionals if positionals else []) + command
    return positionals + options + command


def command_line(parser, values):
    """
    The arguments with which parser gives these values.  Raises NotRepeatable,
    with the reason, if none are found: each line is read by the parser
    before it is returned.
    """
    for action in _all_actions(parser):
        # to read such an argument opens the file, and can empty it
        if isinstance(action.type, argparse.FileType):
            given = values.get(action.dest)
            if isinstance(action.default, str) or given is not None:
                raise NotRepeatable(_("the argument {} is an open file").format(action.dest))
        # a sub-command that leaves no trace in the values
        if isinstance(action, argparse._SubParsersAction) and action.dest == argparse.SUPPRESS:
            raise NotRepeatable(_("the parser does not say which sub-command was used: "
                                  "add_subparsers() needs dest"))
    known = _known_names(parser)
    wrong = None
    for sparse in (False, True):
        for options_first in (False, True):
            try:
                argv = _build(parser, values, sparse, options_first)
                with contextlib.redirect_stderr(io.StringIO()), \
                     contextlib.redirect_stdout(io.StringIO()):
                    got = vars(parser.parse_args(list(argv)))
            except (Exception, SystemExit): # pylint: disable=broad-except
                continue
            wrong = [k for k in values if k in known and
                     not (k in got and _same(got[k], values[k]))]
            if not wrong:
                return argv
    if wrong:
        raise NotRepeatable(_("no command line gives this value of the argument {}")
                            .format(", ".join(wrong)))
    raise NotRepeatable(_("no command line gives these values of the arguments"))
