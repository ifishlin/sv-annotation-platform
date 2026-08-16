"""Entry point for a real server: `gunicorn wsgi:application`.

`python flask/app.py` runs Flask's development server, which is single
threaded, restarts on every edit and ships a debugger — fine while working on
it, not something to put in front of annotators.

Gunicorn must run with **one worker**. The plan and the callset are read once at
startup and held in the process; a second worker would hold its own copy, and
the admin section's render job and its progress display live in module state
that only one process can see.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "flask"))

from app import app as application  # noqa: E402

if __name__ == "__main__":
    application.run()
