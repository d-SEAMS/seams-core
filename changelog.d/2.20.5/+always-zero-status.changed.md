Thirty-seven C++ functions whose status is always 0 are no longer
`[[nodiscard]]`, among them thirteen `sout::write` functions. A caller of the
installed headers gets no warning when it drops that status; a file that could
not be written is an exception.
