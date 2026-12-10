{{ fullname | escape | underline}}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}

    {% block methods %}
    {% set public_methods = [] %}
    {% for item in methods %}
        {% if not item.startswith("_") %}
            {% set _ = public_methods.append(item) %}
        {% endif %}
    {% endfor %}
    {% if public_methods | length > 0 %}
   .. rubric:: {{ _('Methods:') }}

   .. autosummary::
    {% for item in public_methods %}
      ~{{ name }}.{{ item }}
    {%- endfor %}
    {% endif %}
    {% endblock %}

   {% block attributes %}
   {% if attributes %}
   .. rubric:: {{ _('Attributes:') }}

   .. autosummary::
   {% for item in attributes %}
      ~{{ name }}.{{ item }}
   {%- endfor %}
   {% endif %}
   {% endblock %}
