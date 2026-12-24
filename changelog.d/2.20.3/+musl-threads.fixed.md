LinkCell places its worker threads on musl as well. musl has no
`pthread_attr_setaffinity_np`, so each thread takes its place once it exists.
