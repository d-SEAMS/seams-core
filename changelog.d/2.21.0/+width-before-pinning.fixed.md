On a busy machine a library call chooses the width of its team before it pins
the workers. It pinned a full team, narrowed it, and started the missing
workers again on the cpu of the calling thread when the call returned.
