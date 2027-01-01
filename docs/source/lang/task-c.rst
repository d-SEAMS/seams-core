C
=

The C front returns a status code from every call. The caller allocates and frees the
frame, the neighbour list, the ring handle, and the label buffer.

.. literalinclude:: ../../examples/lang_tasks_c.c
   :language: c

Compile this file as C11 and link ``libseams``.
