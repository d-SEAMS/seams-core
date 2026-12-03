;;; org-cite-sphinx.el --- Export Org Cite to Sphinx roles -*- lexical-binding: t; -*-

(require 'oc)

(org-cite-register-processor 'sphinx
  :cite-styles '(("text" "t") ("nil"))
  :export-citation
  (lambda (citation style _backend _info)
    (format ":cite:%s:`%s`"
            (if (member (car style) '("text" "t")) "t" "p")
            (mapconcat #'identity (org-cite-get-references citation t) ",")))
  :export-bibliography
  (lambda (_keys _files _style _props _backend _info)
    ".. bibliography::\n   :all:\n"))

(add-to-list 'org-cite-export-processors '(rst sphinx))
