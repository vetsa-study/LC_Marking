import logging
import os
import sys

# ANSI colours for console output. Log files are always written as plain text.
RED = "\033[1;31m"
YELLOW = "\033[33m"
GREEN = "\033[32m"
RESET = "\033[0m"


def _enable_windows_ansi():
    """Turn on ANSI colour support in Windows consoles (no-op elsewhere)."""
    if os.name == "nt":
        try:
            import colorama
            colorama.just_fix_windows_console()
        except Exception:
            os.system("")  # enables VT processing in Windows 10+ consoles


def use_color(stream=None):
    """Colour only when writing to a terminal and NO_COLOR is not set."""
    stream = stream or sys.stderr
    return hasattr(stream, "isatty") and stream.isatty() and "NO_COLOR" not in os.environ


def colorize(text, color, stream=None):
    """Wrap text in a colour code if the stream is a terminal."""
    return "{}{}{}".format(color, text, RESET) if use_color(stream) else text


class ColorFormatter(logging.Formatter):
    """Formatter that shows warnings in yellow and errors in bold red."""
    COLORS = {logging.WARNING: YELLOW, logging.ERROR: RED, logging.CRITICAL: RED}

    def __init__(self, fmt=None, stream=None):
        super().__init__(fmt)
        self.stream = stream or sys.stderr

    def format(self, record):
        msg = super().format(record)
        color = self.COLORS.get(record.levelno)
        return colorize(msg, color, self.stream) if color else msg


def create_logger(outdir, name=None, context=None):
    """
    Configure the root logger to write INFO and above to <outdir>/<name>, and
    WARNING and above to the console in colour. `context` (e.g. subject and
    mask name) is prefixed to console messages so it is clear which marking a
    warning belongs to. Call close_logger() when done so the handlers added
    here are removed (other handlers are left alone).
    """
    _enable_windows_ansi()
    logger = logging.getLogger()
    logger.setLevel(logging.DEBUG)
    # create file handler which logs even debug messages
    if not name:
        name = 'lc_cnr.log'
    logfile = os.path.join(outdir, name)
    fh = logging.FileHandler(logfile)
    fh.setLevel(logging.INFO)
    fh.setFormatter(logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s'))
    # console handler: warnings and errors only, coloured
    ch = logging.StreamHandler(sys.stderr)
    ch.setLevel(logging.WARNING)
    prefix = '[{}] '.format(context.replace('%', '%%')) if context else ''
    ch.setFormatter(ColorFormatter(prefix + '%(levelname)s - %(message)s', stream=sys.stderr))
    for h in (fh, ch):
        h._lc_owned = True
        logger.addHandler(h)
    return logger


def close_logger(logger=None):
    """Remove and close only the handlers added by create_logger."""
    logger = logger or logging.getLogger()
    for hndlr in logger.handlers[:]:
        if getattr(hndlr, "_lc_owned", False):
            logger.removeHandler(hndlr)
            hndlr.close()
